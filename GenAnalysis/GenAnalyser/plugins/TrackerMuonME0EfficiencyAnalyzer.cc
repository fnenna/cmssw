// -*- C++ -*-
//
// Package:    Analyzers/TrackerMuonME0EfficiencyAnalyzer
// Class:      TrackerMuonME0EfficiencyAnalyzer
//
// Minimal analyzer for ME0 tracker-muon efficiency.
//
// A gen muon is counted as reconstructed (isTrackerMuonME0 = 1) if there
// exists a reco::Muon satisfying ALL of the following:
//
//   (a) muon.isTrackerMuon()
//          reco flag set by CMSSW — just read, not recomputed.
//
//   (b) muon.innerTrack().key() is in trackTruthToReco[genMuonId]
//          The inner tracker track is truth-matched to this gen muon.
//
//   (c) At least one ME0 segment in muon.matches() has a gemSegmentRef
//       whose key is in gemSegmentTruthToReco[genMuonId]
//          The ME0 segment itself is also truth-matched to this gen muon.
//
// Implementation
// ──────────────
//   Step 1 [Reco side, once per event]
//     Scan reco::Muon collection; for every tracker muon with ≥1 ME0 match,
//     store:   innerTrack().key()  →  { nME0chambers, {me0SegmentKeys} }
//
//   Step 2 [Truth side, per gen muon]
//     For gen muon id:
//       • read trackTruthToReco[id]  → set of truth-matched track keys
//       • read gemSegmentTruthToReco[id] → set of truth-matched segment keys
//     For each truth-matched track key that is also in Step 1's index,
//     check whether any of that muon's ME0 segment keys overlap with the
//     truth-matched segment keys → isTrackerMuonME0 = 1.
//
// TTree branches (minimal):
//   genPt / genEta / genPhi  — gen-muon kinematics (efficiency denominator)
//   hasTrackMatch            — ≥1 truth-matched track exists (debug)
//   hasGemSegMatch           — ≥1 truth-matched ME0 seg exists (debug)
//   nME0SegMatches           — ME0 chamber count of the matched reco muon
//   isTrackerMuonME0         — efficiency numerator: (a)+(b)+(c)
//   isPFAlgoMuonME0          — same, and the matched muon passes
//                              PFMuonAlgo::isMuon(muonRef)  (Phase-1 PF muon ID)
//   isPFMuonME0              — same, and the matched muon has
//                              muon.isPFMuon()             (Phase-2 PF muon flag)
//
// Muon categories: the tracker muons above are the starting set; the two PF
// categories are SUBSETS of it, flagged per muon:
//   pfAlgoIsMuon = PFMuonAlgo::isMuon(muonRef)
//   isPFMuon     = muon.isPFMuon()
// Every quantity (efficiency, fake rate and its categories) is obtained for a
// category by requiring the corresponding flag, e.g. in the trackerMuons tree
// fake rate of PF muons = Entries("isPFMuon && isFake") / Entries("isPFMuon").
//
// Fake rate (TTree "trackerMuons", one entry per reco tracker muon with ≥1
// ME0 segment from the same GEMSegmentCollection as the truth map):
//   The track→truth and segment→truth associations are obtained by inverting
//   the truth→reco maps, so the same matching criterion as for the efficiency
//   is used. A reco object is "associated" if it appears in the row of any
//   truth particle with |pdgId| == 13 (no gen pT cut).
//     isFake        — track OR segment not associated to a gen muon
//     isFakeTrack   — track NOT associated, segment associated
//     isFakeSegment — track associated, segment NOT associated
//     isFakeBoth    — neither track nor segment associated
//   (isFakeTrack + isFakeSegment + isFakeBoth == isFake.)
//     isMismatch    — both associated, but to DIFFERENT gen muons
//                     (not counted in isFake)
//   The segment counts as associated if ANY of the muon's ME0 segments is.
//
// For every gen muon passing (a)+(b)+(c), the features of each ME0 segment of
// the tracker muon that is truth-matched to that gen muon are printed to stdout
// (GEMSegment properties, muon-segment match residuals/pulls, truth score).
//
// IMPORTANT: the track truth→reco map must be built on the same track
// collection the reco::Muon inner tracks point to (offline "generalTracks" for
// the RECO "muons" collection), otherwise track keys are not comparable.
//
// Purity criterion (2026-12-11): with minPurity > 0 (default 0.6) a reco track / ME0 segment is
// associated to a truth particle only if its RECO purity w.r.t. that particle (1 - score of the
// RecoToTruthFixed row: shared rechits / rechits of the reco object, the particle branch including
// its descendants) is >= minPurity. This replaces "any shared hit" in (b), (c) and in the fake
// rate. minPurity = 0 restores the old behaviour (any entry of the TruthToReco row).
// Origin of each tracker muon (trackerMuons tree, branch "origin"), from the best particle of the
// track (first entry of its RecoToTruthFixed row) with purity >= minPurity:
//   0 muon signal: track and one segment associated to the same muon, isSignal
//   1 muon pile-up: same, muon from pile-up
//   2 muon other: same, muon of the signal event that is not isSignal
//   3 track from a muon, no segment associated to that muon
//   4 fake pile-up: track from a pile-up particle that is not a muon
//   5 fake no pile-up: track from a non-muon of the signal event
//   6 fake combinatorial: track not associated to any particle
// isDecayInFlight: origin 4/5 and one segment associated to a muon that descends from the
// particle of the track (the segment purity w.r.t. the branch of the track particle is >= minPurity).
//
// CMSSW_20_1_0_pre6 port: in addition, the ME0 muon-ID record of the TICL muon pass
// (ValueMaps of ticlCandidate on the tracks, MuonInterpretationAlgo::MuonIDInfo) is read
// on the inner track of each tracker muon: me0id* branches in both trees (in genMuons,
// those of the muon passing (a)+(b)+(c)). Missing ValueMaps (no TICL muon ID in the job):
// the branches keep their defaults (-2 = not available).
//

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/InputTag.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "CommonTools/UtilAlgos/interface/TFileService.h"

// Reco muon
#include "DataFormats/MuonReco/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonFwd.h"
#include "DataFormats/MuonDetId/interface/MuonSubdetId.h"
#include "DataFormats/MuonDetId/interface/GEMDetId.h"
#include "RecoParticleFlow/PFProducer/interface/PFMuonAlgo.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/Common/interface/ValueMap.h"

// Geometry (global position of the ME0 segments)
#include "Geometry/GEMGeometry/interface/GEMGeometry.h"
#include "Geometry/Records/interface/MuonGeometryRecord.h"

// GEM segment collection (for ProductID cross-check and GEMSegmentRef type)
#include "DataFormats/GEMRecHit/interface/GEMSegment.h"
#include "DataFormats/GEMRecHit/interface/GEMSegmentCollection.h"

// Truth graph & association maps
#include "SimDataFormats/Associations/interface/TICLAssociationMap.h"
#include "SimDataFormats/TruthInfo/interface/Graph.h"

#include "TTree.h"

class TrackerMuonME0EfficiencyAnalyzer
    : public edm::one::EDAnalyzer<edm::one::SharedResources> {
public:
  explicit TrackerMuonME0EfficiencyAnalyzer(edm::ParameterSet const&);
  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  using MapType = ticl::TICLAssociationMap<ticl::mapWithSharedEnergyAndScore>;
  using AssocElement = ticl::AssociationElement<std::pair<ticl::SharedEnergyType, float>>;

  // One ME0 segment matched to a tracker muon (pointers into the event products)
  struct ME0SegmentMatchInfo {
    const reco::MuonChamberMatch* chamber;  // ME0 chamber match (track extrapolation)
    const reco::MuonSegmentMatch* segment;  // segment match (holds the gemSegmentRef)
  };

  // Per-muon reco-side info stored in the event-level index (Step 1)
  struct TrackerMuonME0Info {
    const reco::Muon* muon;
    int nME0;                                  // number of ME0 chamber matches
    bool pfAlgoIsMuon;                         // PFMuonAlgo::isMuon(muonRef)  (Phase-1)
    bool isPFMuon;                             // muon.isPFMuon()              (Phase-2)
    std::vector<ME0SegmentMatchInfo> segments; // ME0 segments with a valid gemSegmentRef
    reco::TrackRef track;                      // inner track (key of the muon-ID ValueMaps)
  };

  // ME0 muon-ID record of the inner track (defaults -2: ValueMaps not available)
  struct ME0IDRecord {
    int category = -2, accepted = -2, wp = -2, kfNValidHits = -2;
    float score = -2.f;
  };
  ME0IDRecord me0idOf(reco::TrackRef const& track, edm::Event const& event) const;

  void beginJob() override;
  void analyze(edm::Event const&, edm::EventSetup const&) override;
  void endJob() override;

  void printME0SegmentFeatures(ME0SegmentMatchInfo const& match,
                               float truthSharedEnergy,
                               float truthScore,
                               GEMGeometry const& gemGeom) const;

  // ── Config ──────────────────────────────────────────────────────────────────
  const float muonMinPt_;
  const bool verbose_;
  const bool printSegmentFeatures_;

  // ── Tokens ──────────────────────────────────────────────────────────────────
  const edm::EDGetTokenT<truth::Graph>          graphToken_;
  const edm::EDGetTokenT<reco::MuonCollection> recoMuonsToken_;
  const edm::EDGetTokenT<reco::TrackCollection> tracksToken_;
  const edm::EDGetTokenT<GEMSegmentCollection> gemSegmentsToken_;
  const edm::EDGetTokenT<MapType>              trackTruthToRecoToken_;
  const edm::EDGetTokenT<MapType>              gemSegmentTruthToRecoToken_;
  const edm::EDGetTokenT<MapType>              trackRecoToTruthToken_;       // Fixed working point
  const edm::EDGetTokenT<MapType>              gemSegmentRecoToTruthToken_;  // Fixed working point
  const float minPurity_;
  const edm::ESGetToken<GEMGeometry, MuonGeometryRecord> gemGeomToken_;
  // ME0 muon ID of the TICL muon pass (ValueMaps on the tracks)
  const edm::EDGetTokenT<edm::ValueMap<int>> me0idCategoryToken_;
  const edm::EDGetTokenT<edm::ValueMap<int>> me0idAcceptedToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> me0idScoreToken_;
  const edm::EDGetTokenT<edm::ValueMap<int>> me0idWPToken_;
  const edm::EDGetTokenT<edm::ValueMap<int>> me0idKFNValidHitsToken_;

  // ── ROOT output ─────────────────────────────────────────────────────────────
  TTree* muonTree_{nullptr};
  TTree* recoMuonTree_{nullptr};

  unsigned int       b_run{};
  unsigned int       b_lumi{};
  unsigned long long b_event{};

  float b_genPt{};
  float b_genEta{};
  float b_genPhi{};
  int b_genId{};             // index of the muon in the truth graph
  int b_genIsSignal{};       // 1 = signal (e.g. the gun muons), 0 = pileup
  int b_genIsFromPileup{};   // 1 = pile-up

  int b_hasTrackMatch{};     // debug: ≥1 truth-matched track for this gen muon
  int b_hasGemSegMatch{};    // debug: ≥1 truth-matched ME0 segment for this gen muon
  int b_nME0SegMatches{};   // debug: ME0 chamber count of the matched reco muon
  int b_isTrackerMuonME0{}; // efficiency numerator: conditions (a)+(b)+(c)
  int b_isPFAlgoMuonME0{};  // (a)+(b)+(c) and PFMuonAlgo::isMuon
  int b_isPFMuonME0{};      // (a)+(b)+(c) and muon.isPFMuon()
  ME0IDRecord b_genMe0id;   // ME0 muon ID of the muon passing (a)+(b)+(c)

  // trackerMuons tree (fake rate)
  float b_recoPt{};
  float b_recoEta{};
  float b_recoPhi{};
  int b_recoCharge{};
  int b_recoIsGlobal{};
  int b_recoNME0Chambers{};
  int b_recoNME0Segs{};
  int b_trkGenMuonId{};       // gen muon associated to the inner track (-1 if none)
  int b_segGenMuonId{};       // gen muon associated to the ME0 segment (-1 if none)
  int b_trkBestTruthPdgId{};  // pdgId of the best truth particle of the track (0 if none)
  int b_segBestTruthPdgId{};  // pdgId of the best truth particle of the segment (0 if none)
  int b_isFake{};
  int b_isFakeTrack{};
  int b_isFakeSegment{};
  int b_isFakeBoth{};
  int b_isMismatch{};
  int b_pfAlgoIsMuon{};
  int b_isPFMuon{};
  ME0IDRecord b_me0id;      // ME0 muon ID of the inner track
  float b_trkPurity{};        // purity of the track w.r.t. trkGenMuonId (0 if none)
  float b_segPurity{};        // max purity of the ME0 segments w.r.t. segGenMuonId (0 if none)
  int b_trkBestId{};          // best particle of the track (first of the RecoToTruthFixed row)
  float b_trkBestPurity{};
  int b_trkBestIsSignal{};
  int b_trkBestIsPU{};
  int b_trkGenMuonIsSignal{};
  int b_trkGenMuonIsPU{};
  int b_origin{};             // see the header
  int b_isDecayInFlight{};
};

// ============================================================================
TrackerMuonME0EfficiencyAnalyzer::TrackerMuonME0EfficiencyAnalyzer(
    edm::ParameterSet const& cfg)
    : muonMinPt_(static_cast<float>(cfg.getParameter<double>("muonMinPt"))),
      verbose_(cfg.getUntrackedParameter<bool>("verbose")),
      printSegmentFeatures_(cfg.getUntrackedParameter<bool>("printSegmentFeatures")),
      graphToken_(consumes<truth::Graph>(
          cfg.getParameter<edm::InputTag>("src"))),
      recoMuonsToken_(consumes<reco::MuonCollection>(
          cfg.getParameter<edm::InputTag>("recoMuons"))),
      tracksToken_(consumes<reco::TrackCollection>(
          cfg.getParameter<edm::InputTag>("tracks"))),
      gemSegmentsToken_(consumes<GEMSegmentCollection>(
          cfg.getParameter<edm::InputTag>("gemSegments"))),
      trackTruthToRecoToken_(consumes<MapType>(
          cfg.getParameter<edm::InputTag>("trackTruthToReco"))),
      gemSegmentTruthToRecoToken_(consumes<MapType>(
          cfg.getParameter<edm::InputTag>("gemSegmentTruthToReco"))),
      trackRecoToTruthToken_(consumes<MapType>(cfg.getParameter<edm::InputTag>("trackRecoToTruth"))),
      gemSegmentRecoToTruthToken_(consumes<MapType>(cfg.getParameter<edm::InputTag>("gemSegmentRecoToTruth"))),
      minPurity_(static_cast<float>(cfg.getParameter<double>("minPurity"))),
      gemGeomToken_(esConsumes<GEMGeometry, MuonGeometryRecord>()),
      me0idCategoryToken_(consumes<edm::ValueMap<int>>(cfg.getParameter<edm::InputTag>("me0idCategory"))),
      me0idAcceptedToken_(consumes<edm::ValueMap<int>>(cfg.getParameter<edm::InputTag>("me0idAccepted"))),
      me0idScoreToken_(consumes<edm::ValueMap<float>>(cfg.getParameter<edm::InputTag>("me0idScore"))),
      me0idWPToken_(consumes<edm::ValueMap<int>>(cfg.getParameter<edm::InputTag>("me0idWP"))),
      me0idKFNValidHitsToken_(consumes<edm::ValueMap<int>>(cfg.getParameter<edm::InputTag>("me0idKFNValidHits"))) {
  usesResource("TFileService");
}

// ============================================================================
void TrackerMuonME0EfficiencyAnalyzer::beginJob() {
  edm::Service<TFileService> fs;
  muonTree_ = fs->make<TTree>(
      "genMuons",
      "One entry per gen muon; isTrackerMuonME0 is the efficiency numerator");

  muonTree_->Branch("run",   &b_run,   "run/i");
  muonTree_->Branch("lumi",  &b_lumi,  "lumi/i");
  muonTree_->Branch("event", &b_event, "event/l");

  muonTree_->Branch("genPt",  &b_genPt,  "genPt/F");
  muonTree_->Branch("genEta", &b_genEta, "genEta/F");
  muonTree_->Branch("genPhi", &b_genPhi, "genPhi/F");
  muonTree_->Branch("genId",    &b_genId,       "genId/I");
  muonTree_->Branch("isSignal", &b_genIsSignal, "isSignal/I");
  muonTree_->Branch("isFromPileup", &b_genIsFromPileup, "isFromPileup/I");

  muonTree_->Branch("hasTrackMatch",    &b_hasTrackMatch,    "hasTrackMatch/I");
  muonTree_->Branch("hasGemSegMatch",   &b_hasGemSegMatch,   "hasGemSegMatch/I");
  muonTree_->Branch("nME0SegMatches",   &b_nME0SegMatches,   "nME0SegMatches/I");
  muonTree_->Branch("isTrackerMuonME0", &b_isTrackerMuonME0, "isTrackerMuonME0/I");
  muonTree_->Branch("isPFAlgoMuonME0",  &b_isPFAlgoMuonME0,  "isPFAlgoMuonME0/I");
  muonTree_->Branch("isPFMuonME0",      &b_isPFMuonME0,      "isPFMuonME0/I");
  muonTree_->Branch("me0idCategory",     &b_genMe0id.category,     "me0idCategory/I");
  muonTree_->Branch("me0idAccepted",     &b_genMe0id.accepted,     "me0idAccepted/I");
  muonTree_->Branch("me0idScore",        &b_genMe0id.score,        "me0idScore/F");
  muonTree_->Branch("me0idWP",           &b_genMe0id.wp,           "me0idWP/I");
  muonTree_->Branch("me0idKFNValidHits", &b_genMe0id.kfNValidHits, "me0idKFNValidHits/I");

  recoMuonTree_ = fs->make<TTree>(
      "trackerMuons",
      "One entry per reco tracker muon with >=1 ME0 segment; isFake* for the fake rate");

  recoMuonTree_->Branch("run",   &b_run,   "run/i");
  recoMuonTree_->Branch("lumi",  &b_lumi,  "lumi/i");
  recoMuonTree_->Branch("event", &b_event, "event/l");

  recoMuonTree_->Branch("pt",           &b_recoPt,           "pt/F");
  recoMuonTree_->Branch("eta",          &b_recoEta,          "eta/F");
  recoMuonTree_->Branch("phi",          &b_recoPhi,          "phi/F");
  recoMuonTree_->Branch("charge",       &b_recoCharge,       "charge/I");
  recoMuonTree_->Branch("isGlobal",     &b_recoIsGlobal,     "isGlobal/I");
  recoMuonTree_->Branch("nME0Chambers", &b_recoNME0Chambers, "nME0Chambers/I");
  recoMuonTree_->Branch("nME0Segs",     &b_recoNME0Segs,     "nME0Segs/I");

  recoMuonTree_->Branch("trkGenMuonId",      &b_trkGenMuonId,      "trkGenMuonId/I");
  recoMuonTree_->Branch("segGenMuonId",      &b_segGenMuonId,      "segGenMuonId/I");
  recoMuonTree_->Branch("trkBestTruthPdgId", &b_trkBestTruthPdgId, "trkBestTruthPdgId/I");
  recoMuonTree_->Branch("segBestTruthPdgId", &b_segBestTruthPdgId, "segBestTruthPdgId/I");

  recoMuonTree_->Branch("isFake",        &b_isFake,        "isFake/I");
  recoMuonTree_->Branch("isFakeTrack",   &b_isFakeTrack,   "isFakeTrack/I");
  recoMuonTree_->Branch("isFakeSegment", &b_isFakeSegment, "isFakeSegment/I");
  recoMuonTree_->Branch("isFakeBoth",    &b_isFakeBoth,    "isFakeBoth/I");
  recoMuonTree_->Branch("isMismatch",    &b_isMismatch,    "isMismatch/I");

  recoMuonTree_->Branch("pfAlgoIsMuon", &b_pfAlgoIsMuon, "pfAlgoIsMuon/I");
  recoMuonTree_->Branch("isPFMuon",     &b_isPFMuon,     "isPFMuon/I");
  recoMuonTree_->Branch("me0idCategory",     &b_me0id.category,     "me0idCategory/I");
  recoMuonTree_->Branch("me0idAccepted",     &b_me0id.accepted,     "me0idAccepted/I");
  recoMuonTree_->Branch("me0idScore",        &b_me0id.score,        "me0idScore/F");
  recoMuonTree_->Branch("me0idWP",           &b_me0id.wp,           "me0idWP/I");
  recoMuonTree_->Branch("me0idKFNValidHits", &b_me0id.kfNValidHits, "me0idKFNValidHits/I");
  recoMuonTree_->Branch("trkPurity",          &b_trkPurity,          "trkPurity/F");
  recoMuonTree_->Branch("segPurity",          &b_segPurity,          "segPurity/F");
  recoMuonTree_->Branch("trkBestId",          &b_trkBestId,          "trkBestId/I");
  recoMuonTree_->Branch("trkBestPurity",      &b_trkBestPurity,      "trkBestPurity/F");
  recoMuonTree_->Branch("trkBestIsSignal",    &b_trkBestIsSignal,    "trkBestIsSignal/I");
  recoMuonTree_->Branch("trkBestIsPU",        &b_trkBestIsPU,        "trkBestIsPU/I");
  recoMuonTree_->Branch("trkGenMuonIsSignal", &b_trkGenMuonIsSignal, "trkGenMuonIsSignal/I");
  recoMuonTree_->Branch("trkGenMuonIsPU",     &b_trkGenMuonIsPU,     "trkGenMuonIsPU/I");
  recoMuonTree_->Branch("origin",             &b_origin,             "origin/I");
  recoMuonTree_->Branch("isDecayInFlight",    &b_isDecayInFlight,    "isDecayInFlight/I");
}

// ============================================================================
TrackerMuonME0EfficiencyAnalyzer::ME0IDRecord TrackerMuonME0EfficiencyAnalyzer::me0idOf(
    reco::TrackRef const& track, edm::Event const& event) const {
  ME0IDRecord r;
  if (track.isNull())
    return r;
  // read one value, if the ValueMap exists and is keyed on the collection of the track
  auto get = [&](auto const& token, auto& out) {
    auto const h = event.getHandle(token);
    if (h.isValid() && h->contains(track.id()))
      out = (*h)[track];
  };
  get(me0idCategoryToken_, r.category);
  get(me0idAcceptedToken_, r.accepted);
  get(me0idScoreToken_, r.score);
  get(me0idWPToken_, r.wp);
  get(me0idKFNValidHitsToken_, r.kfNValidHits);
  return r;
}

// ============================================================================
void TrackerMuonME0EfficiencyAnalyzer::endJob() {
  edm::LogInfo("TrackerMuonME0EfficiencyAnalyzer")
      << "endJob: genMuons="
      << (muonTree_ ? muonTree_->GetEntries() : -1) << " entries, trackerMuons="
      << (recoMuonTree_ ? recoMuonTree_->GetEntries() : -1) << " entries";
}

// ============================================================================
void TrackerMuonME0EfficiencyAnalyzer::printME0SegmentFeatures(
    ME0SegmentMatchInfo const& match,
    float truthSharedEnergy,
    float truthScore,
    GEMGeometry const& gemGeom) const {
  reco::MuonSegmentMatch const& segMatch = *match.segment;
  GEMSegment const& seg = *segMatch.gemSegmentRef;

  const GEMDetId segId = seg.gemDetId();
  const LocalPoint lp = seg.localPosition();
  const LocalVector ld = seg.localDirection();
  const LocalError le = seg.localPositionError();

  std::cout << "    ── ME0 segment key=" << segMatch.gemSegmentRef.key()
            << "  " << segId << "\n";
  std::cout << "       truth match       : sharedEnergy=" << truthSharedEnergy
            << " score=" << truthScore << "\n";
  std::cout << "       nRecHits=" << seg.nRecHits()
            << " chi2=" << seg.chi2() << " ndof=" << seg.degreesOfFreedom()
            << " chi2/ndof="
            << (seg.degreesOfFreedom() > 0 ? seg.chi2() / seg.degreesOfFreedom() : -1.)
            << " BX=" << seg.bunchX() << " deltaPhi=" << seg.deltaPhi() << "\n";
  std::cout << "       local pos  (x,y)  : (" << lp.x() << ", " << lp.y()
            << ") +- (" << std::sqrt(le.xx()) << ", " << std::sqrt(le.yy()) << ") cm\n";
  std::cout << "       local dir  (x,y,z): (" << ld.x() << ", " << ld.y() << ", " << ld.z() << ")\n";

  if (GeomDet const* det = gemGeom.idToDet(segId)) {
    const GlobalPoint gp = det->toGlobal(lp);
    const GlobalVector gd = det->toGlobal(ld);
    std::cout << "       global pos        : eta=" << gp.eta() << " phi=" << gp.phi()
              << " r=" << gp.perp() << " z=" << gp.z() << "\n";
    std::cout << "       global dir        : eta=" << gd.eta() << " phi=" << gd.phi() << "\n";
  }
}

// ============================================================================
void TrackerMuonME0EfficiencyAnalyzer::analyze(edm::Event const& event,
                                                edm::EventSetup const& setup) {
  // ── Fetch products ──────────────────────────────────────────────────────────
  auto const& graph = event.get(graphToken_);
  auto const& gemGeom = setup.getData(gemGeomToken_);

  auto const recoMuonsH             = event.getHandle(recoMuonsToken_);
  auto const tracksH                = event.getHandle(tracksToken_);
  auto const gemSegmentsH           = event.getHandle(gemSegmentsToken_);
  auto const trackTruthToRecoH      = event.getHandle(trackTruthToRecoToken_);
  auto const gemSegmentTruthToRecoH = event.getHandle(gemSegmentTruthToRecoToken_);

  const bool trackMapValid =
      trackTruthToRecoH.isValid() &&
      trackTruthToRecoH->size() == graph.nParticles();

  const bool gemMapValid =
      gemSegmentTruthToRecoH.isValid() &&
      gemSegmentTruthToRecoH->size() == graph.nParticles();

  // ProductIDs of the track / GEM segment collections consumed by the
  // association maps. A muon's innerTrack / gemSegmentRef is accepted only if it
  // points to the SAME product; otherwise the key() integers are not comparable.
  // RecoToTruthFixed rows: one per reco object, (particle, 1 - purity); purity w.r.t. a particle
  auto const trackRecoToTruthH = event.getHandle(trackRecoToTruthToken_);
  auto const gemSegmentRecoToTruthH = event.getHandle(gemSegmentRecoToTruthToken_);
  const bool usePurity = minPurity_ > 0.f;
  if (usePurity && (!trackRecoToTruthH.isValid() || !gemSegmentRecoToTruthH.isValid()))
    throw cms::Exception("Configuration") << "minPurity > 0 needs trackRecoToTruth and gemSegmentRecoToTruth";
  // purity of reco object `key` w.r.t. particle `id` (0 if not in the row)
  auto purityOf = [](edm::Handle<MapType> const& h, unsigned int key, unsigned int id) {
    if (!h.isValid() || key >= h->size())
      return 0.f;
    for (auto const& e : (*h)[key])
      if (e.index() == id)
        return 1.f - e.score();
    return 0.f;
  };
  // associated: purity >= minPurity, or (minPurity = 0) any shared hit
  auto passes = [&](float purity) { return usePurity ? purity >= minPurity_ : true; };

  const edm::ProductID trackProdId =
      tracksH.isValid() ? tracksH.id() : edm::ProductID{};
  const edm::ProductID gemSegProdId =
      gemSegmentsH.isValid() ? gemSegmentsH.id() : edm::ProductID{};

  // ── Event ID ────────────────────────────────────────────────────────────────
  b_run   = event.id().run();
  b_lumi  = event.luminosityBlock();
  b_event = event.id().event();

  // ── Step 1 [Reco side]: build index of tracker muons with ME0 ───────────────
  //
  // For every reco::Muon satisfying:
  //   • isTrackerMuon()             (reco flag, already set by CMSSW)
  //   • innerTrack() from the same track collection as the truth map
  //   • ≥1 ME0 chamber in matches()
  //
  // we store:  innerTrack().key()  →  TrackerMuonME0Info { muon, nME0, segments }
  //
  // Note: in Phase-2 CMSSW, ME0 chambers appear in muon.matches() as
  //   detector == MuonSubdetId::GEM  &&  GEMDetId(chamber.id).station() == 0
  // and their segments are stored in chamber.gemMatches (gemSegmentRef).

  std::unordered_map<unsigned int, TrackerMuonME0Info> recoIndex;
  // key: innerTrack().key()
  std::vector<unsigned int> recoOrder;  // keys in reco::Muon collection order

  if (recoMuonsH.isValid()) {
    for (unsigned int iMu = 0; iMu < recoMuonsH->size(); ++iMu) {
      reco::Muon const& muon = (*recoMuonsH)[iMu];
      if (!muon.isTrackerMuon())          continue;
      if (!muon.innerTrack().isNonnull()) continue;
      if (muon.innerTrack().id() != trackProdId) continue;

      TrackerMuonME0Info info{&muon, 0,
                              PFMuonAlgo::isMuon(reco::MuonRef(recoMuonsH, iMu)),
                              muon.isPFMuon(), {}, muon.innerTrack()};

      for (auto const& chamber : muon.matches()) {
        if (chamber.detector() != MuonSubdetId::GEM) continue;
        if (GEMDetId(chamber.id).station() != 0)     continue;  // 0 = ME0
        ++info.nME0;
        for (auto const& seg : chamber.gemMatches) {
          if (seg.gemSegmentRef.isNonnull() &&
              seg.gemSegmentRef.id() == gemSegProdId)
            info.segments.push_back({&chamber, &seg});
        }
      }

      if (info.nME0 == 0) continue;
      recoOrder.push_back(muon.innerTrack().key());
      recoIndex[muon.innerTrack().key()] = std::move(info);
    }
  }

  // ── Step 2 [Truth side]: loop gen muons ─────────────────────────────────────
  for (unsigned int id = 0; id < graph.nParticles(); ++id) {
    if (std::abs(graph.particle(id).pdgId()) != 13) continue;

    auto const& p = graph.particles()[id];
    if (static_cast<float>(p.momentum.pt()) < muonMinPt_) continue;

    b_genPt  = static_cast<float>(p.momentum.pt());
    b_genEta = static_cast<float>(p.momentum.eta());
    b_genPhi = static_cast<float>(p.momentum.phi());
    b_genId       = static_cast<int>(id);
    b_genIsSignal = graph.particle(id).isSignal() ? 1 : 0;
    b_genIsFromPileup = graph.particle(id).isFromPileup() ? 1 : 0;

    b_hasTrackMatch    = 0;
    b_hasGemSegMatch   = 0;
    b_nME0SegMatches   = 0;
    b_isTrackerMuonME0 = 0;
    b_isPFAlgoMuonME0  = 0;
    b_isPFMuonME0      = 0;
    b_genMe0id         = ME0IDRecord{};

    // Reco track keys truth-matched to this gen muon
    std::unordered_set<unsigned int> truthMatchedTrackKeys;
    if (trackMapValid) {
      auto const& row = (*trackTruthToRecoH)[id];
      for (auto const& entry : row)
        if (passes(usePurity ? purityOf(trackRecoToTruthH, entry.index(), id) : 1.f))
          truthMatchedTrackKeys.insert(entry.index());
      b_hasTrackMatch = truthMatchedTrackKeys.empty() ? 0 : 1;
    }

    // Reco GEM segment keys truth-matched to this gen muon → association element
    std::unordered_map<unsigned int, AssocElement const*> truthMatchedSegs;
    if (gemMapValid) {
      auto const& row = (*gemSegmentTruthToRecoH)[id];
      for (auto const& entry : row)
        if (passes(usePurity ? purityOf(gemSegmentRecoToTruthH, entry.index(), id) : 1.f))
          truthMatchedSegs.emplace(entry.index(), &entry);
      b_hasGemSegMatch = truthMatchedSegs.empty() ? 0 : 1;
    }

    // Look for a reco tracker muon whose:
    //   (b) inner track is truth-matched to this gen muon
    //   (c) at least one ME0 segment is also truth-matched to this gen muon
    for (auto const& trackKey : truthMatchedTrackKeys) {
      auto it = recoIndex.find(trackKey);
      if (it == recoIndex.end()) continue;  // this track is not from a tracker muon w/ ME0

      TrackerMuonME0Info const& info = it->second;
      std::vector<std::pair<ME0SegmentMatchInfo const*, AssocElement const*>> matched;
      for (auto const& segInfo : info.segments) {
        auto sit = truthMatchedSegs.find(segInfo.segment->gemSegmentRef.key());
        if (sit != truthMatchedSegs.end())
          matched.emplace_back(&segInfo, sit->second);
      }
      if (matched.empty()) continue;

      // All three conditions (a)+(b)+(c) satisfied. Keep looping over the
      // other truth-matched tracks: a later muon may pass a PF flag this one fails.
      if (info.pfAlgoIsMuon) b_isPFAlgoMuonME0 = 1;
      if (info.isPFMuon)     b_isPFMuonME0     = 1;
      if (b_isTrackerMuonME0) continue;  // already printed for this gen muon

      b_isTrackerMuonME0 = 1;
      b_nME0SegMatches   = info.nME0;
      b_genMe0id         = me0idOf(info.track, event);

      // ── Print features of the truth-matched ME0 segment(s) ───────────────
      if (printSegmentFeatures_) {
        for (auto const& [segInfo, assoc] : matched)
          printME0SegmentFeatures(*segInfo, assoc->sharedEnergy(), assoc->score(), gemGeom);
        std::cout << std::flush;
      }
    }

    muonTree_->Fill();
  }

  // ── Step 3 [Fake rate]: loop reco tracker muons ─────────────────────────────
  //
  // Invert the truth→reco maps: for each reco track / GEM segment key, the set
  // of gen muons it is associated to, and the best truth particle of any type
  // (largest shared value) to tell what a fake actually comes from.
  struct RecoToTruth {
    std::unordered_set<unsigned int> genMuons;
    int bestId = -1;
    float bestValue = -1.f;
  };
  auto invert = [&](MapType const& map, edm::Handle<MapType> const& r2t) {
    std::unordered_map<unsigned int, RecoToTruth> out;
    for (unsigned int id = 0; id < map.size(); ++id) {
      const bool isMuon = std::abs(graph.particle(id).pdgId()) == 13;
      for (auto const& entry : map[id]) {
        RecoToTruth& r = out[entry.index()];
        if (isMuon && passes(usePurity ? purityOf(r2t, entry.index(), id) : 1.f))
          r.genMuons.insert(id);
        if (entry.sharedEnergy() > r.bestValue) {
          r.bestValue = entry.sharedEnergy();
          r.bestId = static_cast<int>(id);
        }
      }
    }
    return out;
  };
  const auto trackToTruth = trackMapValid ? invert(*trackTruthToRecoH, trackRecoToTruthH)
                                          : std::unordered_map<unsigned int, RecoToTruth>{};
  const auto segToTruth = gemMapValid ? invert(*gemSegmentTruthToRecoH, gemSegmentRecoToTruthH)
                                      : std::unordered_map<unsigned int, RecoToTruth>{};

  for (unsigned int trackKey : recoOrder) {
    TrackerMuonME0Info const& info = recoIndex.at(trackKey);
    if (info.segments.empty()) continue;  // no ME0 segment → not in the fake-rate denominator

    reco::Muon const& mu = *info.muon;
    b_recoPt           = mu.pt();
    b_recoEta          = mu.eta();
    b_recoPhi          = mu.phi();
    b_recoCharge       = mu.charge();
    b_recoIsGlobal     = mu.isGlobalMuon();
    b_recoNME0Chambers = info.nME0;
    b_recoNME0Segs     = info.segments.size();
    b_pfAlgoIsMuon     = info.pfAlgoIsMuon;
    b_isPFMuon         = info.isPFMuon;
    b_me0id            = me0idOf(info.track, event);

    // Track side
    std::unordered_set<unsigned int> trkMuons;
    b_trkBestTruthPdgId = 0;
    if (auto it = trackToTruth.find(trackKey); it != trackToTruth.end()) {
      trkMuons = it->second.genMuons;
      if (it->second.bestId >= 0)
        b_trkBestTruthPdgId = graph.particle(it->second.bestId).pdgId();
    }

    // Segment side: union over all ME0 segments of this muon
    std::unordered_set<unsigned int> segMuons;
    float segBestValue = -1.f;
    b_segBestTruthPdgId = 0;
    for (auto const& segInfo : info.segments) {
      auto it = segToTruth.find(segInfo.segment->gemSegmentRef.key());
      if (it == segToTruth.end()) continue;
      segMuons.insert(it->second.genMuons.begin(), it->second.genMuons.end());
      if (it->second.bestId >= 0 && it->second.bestValue > segBestValue) {
        segBestValue = it->second.bestValue;
        b_segBestTruthPdgId = graph.particle(it->second.bestId).pdgId();
      }
    }

    // Gen muon ids: prefer one shared by track and segment
    b_trkGenMuonId = -1;
    b_segGenMuonId = -1;
    for (unsigned int id : trkMuons) {
      if (segMuons.count(id)) {
        b_trkGenMuonId = b_segGenMuonId = static_cast<int>(id);
        break;
      }
    }
    if (b_trkGenMuonId < 0 && !trkMuons.empty())
      b_trkGenMuonId = static_cast<int>(*trkMuons.begin());
    if (b_segGenMuonId < 0 && !segMuons.empty())
      b_segGenMuonId = static_cast<int>(*segMuons.begin());

    const bool trkAssoc = !trkMuons.empty();
    const bool segAssoc = !segMuons.empty();

    b_isFake        = (!trkAssoc || !segAssoc) ? 1 : 0;
    b_isFakeTrack   = (!trkAssoc && segAssoc) ? 1 : 0;
    b_isFakeSegment = (trkAssoc && !segAssoc) ? 1 : 0;
    b_isFakeBoth    = (!trkAssoc && !segAssoc) ? 1 : 0;
    b_isMismatch    = (trkAssoc && segAssoc && b_trkGenMuonId != b_segGenMuonId) ? 1 : 0;

    // purities w.r.t. the associated muons
    b_trkPurity = b_trkGenMuonId >= 0 ? purityOf(trackRecoToTruthH, trackKey, b_trkGenMuonId) : 0.f;
    b_segPurity = 0.f;
    if (b_segGenMuonId >= 0)
      for (auto const& segInfo : info.segments)
        b_segPurity = std::max(
            b_segPurity, purityOf(gemSegmentRecoToTruthH, segInfo.segment->gemSegmentRef.key(), b_segGenMuonId));
    b_trkGenMuonIsSignal = b_trkGenMuonId >= 0 && graph.particle(b_trkGenMuonId).isSignal() ? 1 : 0;
    b_trkGenMuonIsPU = b_trkGenMuonId >= 0 && graph.particle(b_trkGenMuonId).isFromPileup() ? 1 : 0;

    // origin, from the best particle of the track (needs the RecoToTruthFixed maps)
    b_trkBestId = -1;
    b_trkBestPurity = 0.f;
    b_trkBestIsSignal = b_trkBestIsPU = 0;
    b_origin = -1;
    b_isDecayInFlight = 0;
    if (trackRecoToTruthH.isValid() && trackKey < trackRecoToTruthH->size() && !(*trackRecoToTruthH)[trackKey].empty()) {
      auto const& first = (*trackRecoToTruthH)[trackKey][0];
      b_trkBestId = static_cast<int>(first.index());
      b_trkBestPurity = 1.f - first.score();
      b_trkBestIsSignal = graph.particle(b_trkBestId).isSignal() ? 1 : 0;
      b_trkBestIsPU = graph.particle(b_trkBestId).isFromPileup() ? 1 : 0;
    }
    if (trackRecoToTruthH.isValid()) {
      const float cut = usePurity ? minPurity_ : 1e-6f;
      if (b_trkBestId < 0 || b_trkBestPurity < cut) {
        b_origin = 6;
      } else if (std::abs(graph.particle(b_trkBestId).pdgId()) == 13) {
        if (b_trkGenMuonId == b_trkBestId && b_segGenMuonId == b_trkBestId)
          b_origin = b_trkGenMuonIsSignal ? 0 : (b_trkGenMuonIsPU ? 1 : 2);
        else
          b_origin = 3;
      } else {
        b_origin = b_trkBestIsPU ? 4 : 5;
        // decay in flight: a segment associated to a muon that is not the track particle, and
        // contained in the branch of the track particle
        for (auto const& segInfo : info.segments) {
          const unsigned int sk = segInfo.segment->gemSegmentRef.key();
          if (!gemSegmentRecoToTruthH.isValid() || sk >= gemSegmentRecoToTruthH->size() ||
              (*gemSegmentRecoToTruthH)[sk].empty())
            continue;
          auto const& sb = (*gemSegmentRecoToTruthH)[sk][0];
          if (std::abs(graph.particle(sb.index()).pdgId()) == 13 && static_cast<int>(sb.index()) != b_trkBestId &&
              1.f - sb.score() >= cut && purityOf(gemSegmentRecoToTruthH, sk, b_trkBestId) >= cut)
            b_isDecayInFlight = 1;
        }
      }
    }

    recoMuonTree_->Fill();
  }
}

// ============================================================================
void TrackerMuonME0EfficiencyAnalyzer::fillDescriptions(
    edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<double>("muonMinPt", 0.3)
      ->setComment("Minimum gen-muon pT [GeV] for the denominator");
  desc.addUntracked<bool>("verbose", false)
      ->setComment("Print every ME0 chamber match of every tracker muon");
  desc.addUntracked<bool>("printSegmentFeatures", true)
      ->setComment("Print the features of the truth-matched ME0 segments (turn off on CRAB)");
  desc.add<edm::InputTag>("src", edm::InputTag("truthLogicalGraphProducer"))
      ->setComment("truth::Graph product");
  desc.add<edm::InputTag>("recoMuons", edm::InputTag("muons"))
      ->setComment("reco::MuonCollection (isTrackerMuon flag must be set by reco)");
  desc.add<edm::InputTag>("tracks", edm::InputTag("generalTracks"))
      ->setComment("Track collection of the muon inner tracks — must be the one used by trackTruthToReco");
  desc.add<edm::InputTag>("gemSegments", edm::InputTag("gemSegments", "", "RECO"))
      ->setComment("GEMSegmentCollection — must be the same product used by gemSegmentTruthToReco");
  desc.add<edm::InputTag>("trackTruthToReco",
      edm::InputTag("allTrackToTruthBranchAssociators", "generalTracksTruthToReco"))
      ->setComment("Truth→reco track map; one row per truth particle");
  desc.add<edm::InputTag>("gemSegmentTruthToReco",
      edm::InputTag("allGEMSegmentToTruthBranchAssociators", "gemSegmentsTruthToReco"))
      ->setComment("Truth→reco GEM segment map; one row per truth particle");
  desc.add<edm::InputTag>("trackRecoToTruth",
      edm::InputTag("allTrackToTruthBranchAssociators", "generalTracksRecoToTruthFixed"))
      ->setComment("Reco→truth track map (Fixed): purity of a track w.r.t. a particle");
  desc.add<edm::InputTag>("gemSegmentRecoToTruth",
      edm::InputTag("allGEMSegmentToTruthBranchAssociators", "gemSegmentsRecoToTruthFixed"))
      ->setComment("Reco→truth GEM segment map (Fixed): purity of a segment w.r.t. a particle");
  desc.add<double>("minPurity", 0.6)
      ->setComment("Minimum reco purity for a track / segment to be associated to a particle; 0 = any shared hit");
  desc.add<edm::InputTag>("me0idCategory", edm::InputTag("ticlCandidate", "muonIDCategory"));
  desc.add<edm::InputTag>("me0idAccepted", edm::InputTag("ticlCandidate", "muonIDAccepted"));
  desc.add<edm::InputTag>("me0idScore", edm::InputTag("ticlCandidate", "muonIDScore"));
  desc.add<edm::InputTag>("me0idWP", edm::InputTag("ticlCandidate", "muonIDWP"));
  desc.add<edm::InputTag>("me0idKFNValidHits", edm::InputTag("ticlCandidate", "muonIDKFNValidHits"));
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(TrackerMuonME0EfficiencyAnalyzer);