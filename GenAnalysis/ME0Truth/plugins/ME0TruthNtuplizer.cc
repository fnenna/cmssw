// ME0TruthNtuplizer: the truth-graph association maps of the tracks and of the ME0 (GE0)
// segments of the tracker muons, as continuous quantities, so that the matching criterion
// (e.g. a reco purity >= 0.6) is chosen in the analysis and not at production.
//
// Definitions (metric SharedHits of AllRecoToTruthBranchAssociatorsProducer; a "branch" is a
// truth particle with all its descendants):
//   purity      reco-normalised:  shared rechits / rechits of the reco object = 1 - score of
//               the RecoToTruthFixed row (one entry per candidate particle)
//   truthFrac   truth-normalised: branch cells covered / branch cells = 1 - reverseScore
//               (score of the TruthToReco row)
//   adaptive    the single particle of the RecoToTruthAdaptive{Nominal,Tight} rows
// For the segments the cells are (eta partition, strip) when the GEM associator runs on the
// strip-keyed hit index of GEMStripTruthHitIndexProducer, (eta partition) otherwise.
//
// TTree trackerMuons: one entry per reco tracker muon with >= 1 ME0 chamber match (the same
//   selection as TrackerMuonME0EfficiencyAnalyzer). Track: best muon of the Fixed row
//   (trkMu*), its parent (for decays in flight: the parent branch contains the muon), the best
//   particle of any species (trkBest*), the adaptive matches. Segments (vectors, one per ME0
//   segment of the muon): the same, plus the purity w.r.t. the muon of the track.
// TTree genMuons: one entry per truth muon (pt, |eta| window). The candidates (vectors): every
//   tracker muon of the event whose track or one ME0 segment shares hits with this muon, with
//   its track / segment purity and truth fraction w.r.t. it and its PF / ME0-ID flags. An
//   efficiency at a threshold X is "a candidate with trkPurity >= X and segPurity >= X".
// The ME0 muon-ID ValueMaps are optional (-2 when absent).
//
// Muon segments of every subdetector (mseg* vectors of trackerMuons, one entry per DT, CSC or
// GEM segment matched to the muon in any chamber, any arbitration; msegMask holds the
// arbitration bits): association of the merged segment collection of MuonSegmentMergerProducer
// (DT, CSC, GEM in this order) by AllMuonSegmentToTruthBranchAssociatorsProducer on the
// cell-keyed hit index of MuonCellTruthHitIndexProducer (DT (layer, wire), CSC (layer, strip),
// GEM (eta partition, strip)). msegSubdet is the MuonSubdetId (1 DT, 2 CSC, 4 GEM), msegStation
// the station (DT 1-4, CSC 1-4, GEM 0-2), msegRing the ring (DT: wheel), msegRegion the endcap
// (+1 / -1; DT: 0), msegChamber the chamber (DT: sector). Empty when the merged collection or
// its maps are not in the event.

#include <algorithm>
#include <cmath>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "CommonTools/UtilAlgos/interface/TFileService.h"
#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/GEMRecHit/interface/GEMSegment.h"
#include "DataFormats/GEMRecHit/interface/GEMSegmentCollection.h"
#include "DataFormats/CSCRecHit/interface/CSCSegment.h"
#include "DataFormats/CSCRecHit/interface/CSCSegmentCollection.h"
#include "DataFormats/DTRecHit/interface/DTRecSegment4D.h"
#include "DataFormats/DTRecHit/interface/DTRecSegment4DCollection.h"
#include "DataFormats/MuonDetId/interface/CSCDetId.h"
#include "DataFormats/MuonDetId/interface/DTChamberId.h"
#include "DataFormats/TrackingRecHit/interface/TrackingRecHitFwd.h"
#include "DataFormats/MuonDetId/interface/GEMDetId.h"
#include "DataFormats/MuonDetId/interface/MuonSubdetId.h"
#include "DataFormats/MuonReco/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonFwd.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/InputTag.h"
#include "PhysicsTools/TruthInfo/interface/RecoHitAdapters.h"
#include "RecoParticleFlow/PFProducer/interface/PFMuonAlgo.h"
#include "SimDataFormats/Associations/interface/TICLAssociationMap.h"
#include "SimDataFormats/TruthInfo/interface/Graph.h"

#include "TTree.h"

namespace {
  using MapType = ticl::TICLAssociationMap<ticl::mapWithSharedEnergyAndScore>;

  // one particle of a row: reco purity (or truth fraction) and shared rechits
  struct Match {
    int id = -1;
    float purity = 0.f;
    float shared = 0.f;
  };

  // the entries of one row of a map, or an empty row if the map is missing / too short
  template <typename H>
  auto const* rowOf(H const& h, unsigned int i) {
    using Row = std::remove_cvref_t<decltype((*h)[0])>;
    static const Row empty;
    return (h.isValid() && i < h->size()) ? &(*h)[i] : &empty;
  }
}  // namespace

class ME0TruthNtuplizer : public edm::one::EDAnalyzer<edm::one::SharedResources> {
public:
  explicit ME0TruthNtuplizer(edm::ParameterSet const&);
  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  void beginJob() override;
  void analyze(edm::Event const&, edm::EventSetup const&) override;

  struct ME0ID {
    int category = -2, accepted = -2, wp = -2, kfNValidHits = -2;
    float score = -2.f;
  };
  ME0ID me0idOf(reco::TrackRef const& track, edm::Event const& event) const;

  // a tracker muon with ME0 chamber matches
  struct Candidate {
    reco::Muon const* muon;
    reco::TrackRef track;
    bool isPFMuon, pfAlgoIsMuon;
    int nME0Chambers;
    std::vector<reco::MuonSegmentMatch const*> segments;  // ME0 segments of the gemSegments product
    ME0ID me0id;
    // every DT / CSC / GEM segment match: (index in the merged collection, match)
    std::vector<std::pair<unsigned int, reco::MuonSegmentMatch const*>> msegs;
  };

  const double muonMinPt_, genMinAbsEta_, genMaxAbsEta_;
  const edm::EDGetTokenT<truth::Graph> graphToken_;
  const edm::EDGetTokenT<reco::MuonCollection> muonsToken_;
  const edm::EDGetTokenT<reco::TrackCollection> tracksToken_;
  const edm::EDGetTokenT<GEMSegmentCollection> segmentsToken_;
  const edm::EDGetTokenT<MapType> trkFixedToken_, trkAdNomToken_, trkAdTightToken_, trkT2RToken_;
  const edm::EDGetTokenT<MapType> segFixedToken_, segAdNomToken_, segT2RToken_;
  const edm::EDGetTokenT<edm::ValueMap<int>> me0idCategoryToken_, me0idAcceptedToken_, me0idWPToken_,
      me0idKFNValidHitsToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> me0idScoreToken_;
  // all muon segments: the inputs of the merger (for the product ids of the muon refs), the
  // merged collection with its offsets, and its association maps
  const edm::EDGetTokenT<DTRecSegment4DCollection> dtSegmentsToken_;
  const edm::EDGetTokenT<CSCSegmentCollection> cscSegmentsToken_;
  const edm::EDGetTokenT<TrackingRecHitCollection> msegToken_;
  const edm::EDGetTokenT<std::vector<unsigned int>> msegOffsetsToken_;
  const edm::EDGetTokenT<MapType> msegFixedToken_, msegT2RToken_;

  TTree* recoTree_ = nullptr;
  TTree* genTree_ = nullptr;

  unsigned int b_run = 0, b_lumi = 0;
  unsigned long long b_event = 0;

  // ── trackerMuons ──
  int r_index;  // position in the event, referenced by cand_index of genMuons
  float r_pt, r_eta, r_phi;
  int r_charge, r_isGlobal, r_isPFMuon, r_pfAlgoIsMuon, r_nME0Chambers, r_nME0Segs;
  ME0ID r_me0id;
  int r_trkNHits;
  int r_trkBestId, r_trkBestPdgId, r_trkBestIsSignal, r_trkBestIsPU;
  float r_trkBestPurity;
  int r_trkMuIsPU;
  int r_trkMuId, r_trkMuPdgId, r_trkMuIsSignal, r_trkMuParentId, r_trkMuParentPdgId;
  float r_trkMuPurity, r_trkMuShared, r_trkMuTruthFrac, r_trkMuPt, r_trkMuEta, r_trkMuParentPurity;
  int r_trkAdNomId, r_trkAdNomPdgId, r_trkAdTightId, r_trkAdTightPdgId;
  float r_trkAdNomPurity, r_trkAdNomRevScore, r_trkAdTightPurity, r_trkAdTightRevScore;
  float r_segMaxPurityTrkMu;  // max over the segments of the purity w.r.t. the muon of the track
  float r_segMaxPurityAnyMu;  // max over the segments of the purity w.r.t. their own best muon
  std::vector<int> r_segKey, r_segNRecHits, r_segMask, r_segBestId, r_segBestPdgId, r_segMuId, r_segAdNomId,
      r_segAdNomPdgId, r_segBestIsPU;
  // purity of the segment w.r.t. the branch of the particle of the track: >= the segment's own best
  // purity when the segment particle descends from it (decay in flight, secondary)
  std::vector<float> r_segPurityTrkBest;
  std::vector<float> r_segBestPurity, r_segMuPurity, r_segMuShared, r_segMuTruthFrac, r_segPurityTrkMu,
      r_segTruthFracTrkMu, r_segAdNomPurity;
  // all muon segments (DT, CSC, GEM)
  std::vector<int> r_msegKey, r_msegSubdet, r_msegStation, r_msegRing, r_msegRegion, r_msegChamber, r_msegNRecHits,
      r_msegMask, r_msegBestId, r_msegBestPdgId, r_msegBestIsPU, r_msegMuId;
  std::vector<float> r_msegBestPurity, r_msegPurityTrkBest, r_msegMuPurity, r_msegPurityTrkMu, r_msegTruthFracTrkMu;

  // ── genMuons ──
  float g_pt, g_eta, g_phi;
  int g_id, g_pdgId, g_isSignal, g_isFromPileup, g_motherId, g_motherPdgId;
  int g_nTrkShared, g_nSegShared;  // reco objects sharing >= 1 hit (TruthToReco rows)
  float g_bestTrkPurity, g_bestSegPurity;  // over every track / segment of the event
  std::vector<int> c_index, c_isPFMuon, c_pfAlgoIsMuon, c_isGlobal, c_trkIsAdNom, c_segIsAdNom, c_me0idCategory,
      c_me0idWP;
  std::vector<float> c_pt, c_eta, c_trkPurity, c_trkTruthFrac, c_segPurity, c_segTruthFrac, c_me0idScore;
};

ME0TruthNtuplizer::ME0TruthNtuplizer(edm::ParameterSet const& cfg)
    : muonMinPt_(cfg.getParameter<double>("muonMinPt")),
      genMinAbsEta_(cfg.getParameter<double>("genMinAbsEta")),
      genMaxAbsEta_(cfg.getParameter<double>("genMaxAbsEta")),
      graphToken_(consumes(cfg.getParameter<edm::InputTag>("src"))),
      muonsToken_(consumes(cfg.getParameter<edm::InputTag>("muons"))),
      tracksToken_(consumes(cfg.getParameter<edm::InputTag>("tracks"))),
      segmentsToken_(consumes(cfg.getParameter<edm::InputTag>("gemSegments"))),
      trkFixedToken_(consumes(cfg.getParameter<edm::InputTag>("trackRecoToTruthFixed"))),
      trkAdNomToken_(consumes(cfg.getParameter<edm::InputTag>("trackRecoToTruthAdaptiveNominal"))),
      trkAdTightToken_(consumes(cfg.getParameter<edm::InputTag>("trackRecoToTruthAdaptiveTight"))),
      trkT2RToken_(consumes(cfg.getParameter<edm::InputTag>("trackTruthToReco"))),
      segFixedToken_(consumes(cfg.getParameter<edm::InputTag>("segmentRecoToTruthFixed"))),
      segAdNomToken_(consumes(cfg.getParameter<edm::InputTag>("segmentRecoToTruthAdaptiveNominal"))),
      segT2RToken_(consumes(cfg.getParameter<edm::InputTag>("segmentTruthToReco"))),
      me0idCategoryToken_(consumes(cfg.getParameter<edm::InputTag>("me0idCategory"))),
      me0idAcceptedToken_(consumes(cfg.getParameter<edm::InputTag>("me0idAccepted"))),
      me0idWPToken_(consumes(cfg.getParameter<edm::InputTag>("me0idWP"))),
      me0idKFNValidHitsToken_(consumes(cfg.getParameter<edm::InputTag>("me0idKFNValidHits"))),
      me0idScoreToken_(consumes(cfg.getParameter<edm::InputTag>("me0idScore"))),
      dtSegmentsToken_(consumes(cfg.getParameter<edm::InputTag>("dtSegments"))),
      cscSegmentsToken_(consumes(cfg.getParameter<edm::InputTag>("cscSegments"))),
      msegToken_(consumes(cfg.getParameter<edm::InputTag>("muonSegments"))),
      msegOffsetsToken_(consumes(cfg.getParameter<edm::InputTag>("muonSegmentOffsets"))),
      msegFixedToken_(consumes(cfg.getParameter<edm::InputTag>("muonSegmentRecoToTruthFixed"))),
      msegT2RToken_(consumes(cfg.getParameter<edm::InputTag>("muonSegmentTruthToReco"))) {
  usesResource("TFileService");
}

void ME0TruthNtuplizer::beginJob() {
  edm::Service<TFileService> fs;
  recoTree_ = fs->make<TTree>("trackerMuons", "Tracker muons with ME0 chamber matches: truth association");
  genTree_ = fs->make<TTree>("genMuons", "Truth muons: the tracker muons sharing hits with them");

  for (TTree* t : {recoTree_, genTree_}) {
    t->Branch("run", &b_run, "run/i");
    t->Branch("lumi", &b_lumi, "lumi/i");
    t->Branch("event", &b_event, "event/l");
  }
  auto* r = recoTree_;
  r->Branch("index", &r_index, "index/I");
  r->Branch("pt", &r_pt, "pt/F");
  r->Branch("eta", &r_eta, "eta/F");
  r->Branch("phi", &r_phi, "phi/F");
  r->Branch("charge", &r_charge, "charge/I");
  r->Branch("isGlobal", &r_isGlobal, "isGlobal/I");
  r->Branch("isPFMuon", &r_isPFMuon, "isPFMuon/I");
  r->Branch("pfAlgoIsMuon", &r_pfAlgoIsMuon, "pfAlgoIsMuon/I");
  r->Branch("nME0Chambers", &r_nME0Chambers, "nME0Chambers/I");
  r->Branch("nME0Segs", &r_nME0Segs, "nME0Segs/I");
  r->Branch("me0idCategory", &r_me0id.category, "me0idCategory/I");
  r->Branch("me0idAccepted", &r_me0id.accepted, "me0idAccepted/I");
  r->Branch("me0idScore", &r_me0id.score, "me0idScore/F");
  r->Branch("me0idWP", &r_me0id.wp, "me0idWP/I");
  r->Branch("me0idKFNValidHits", &r_me0id.kfNValidHits, "me0idKFNValidHits/I");
  r->Branch("trkNHits", &r_trkNHits, "trkNHits/I");
  r->Branch("trkBestId", &r_trkBestId, "trkBestId/I");
  r->Branch("trkBestPdgId", &r_trkBestPdgId, "trkBestPdgId/I");
  r->Branch("trkBestPurity", &r_trkBestPurity, "trkBestPurity/F");
  r->Branch("trkBestIsSignal", &r_trkBestIsSignal, "trkBestIsSignal/I");
  r->Branch("trkBestIsPU", &r_trkBestIsPU, "trkBestIsPU/I");
  r->Branch("trkMuIsPU", &r_trkMuIsPU, "trkMuIsPU/I");
  r->Branch("trkMuId", &r_trkMuId, "trkMuId/I");
  r->Branch("trkMuPdgId", &r_trkMuPdgId, "trkMuPdgId/I");
  r->Branch("trkMuIsSignal", &r_trkMuIsSignal, "trkMuIsSignal/I");
  r->Branch("trkMuPurity", &r_trkMuPurity, "trkMuPurity/F");
  r->Branch("trkMuShared", &r_trkMuShared, "trkMuShared/F");
  r->Branch("trkMuTruthFrac", &r_trkMuTruthFrac, "trkMuTruthFrac/F");
  r->Branch("trkMuPt", &r_trkMuPt, "trkMuPt/F");
  r->Branch("trkMuEta", &r_trkMuEta, "trkMuEta/F");
  r->Branch("trkMuParentId", &r_trkMuParentId, "trkMuParentId/I");
  r->Branch("trkMuParentPdgId", &r_trkMuParentPdgId, "trkMuParentPdgId/I");
  r->Branch("trkMuParentPurity", &r_trkMuParentPurity, "trkMuParentPurity/F");
  r->Branch("trkAdNomId", &r_trkAdNomId, "trkAdNomId/I");
  r->Branch("trkAdNomPdgId", &r_trkAdNomPdgId, "trkAdNomPdgId/I");
  r->Branch("trkAdNomPurity", &r_trkAdNomPurity, "trkAdNomPurity/F");
  r->Branch("trkAdNomRevScore", &r_trkAdNomRevScore, "trkAdNomRevScore/F");
  r->Branch("trkAdTightId", &r_trkAdTightId, "trkAdTightId/I");
  r->Branch("trkAdTightPdgId", &r_trkAdTightPdgId, "trkAdTightPdgId/I");
  r->Branch("trkAdTightPurity", &r_trkAdTightPurity, "trkAdTightPurity/F");
  r->Branch("trkAdTightRevScore", &r_trkAdTightRevScore, "trkAdTightRevScore/F");
  r->Branch("segMaxPurityTrkMu", &r_segMaxPurityTrkMu, "segMaxPurityTrkMu/F");
  r->Branch("segMaxPurityAnyMu", &r_segMaxPurityAnyMu, "segMaxPurityAnyMu/F");
  r->Branch("segKey", &r_segKey);
  r->Branch("segNRecHits", &r_segNRecHits);
  r->Branch("segMask", &r_segMask);
  r->Branch("segBestId", &r_segBestId);
  r->Branch("segBestPdgId", &r_segBestPdgId);
  r->Branch("segBestPurity", &r_segBestPurity);
  r->Branch("segBestIsPU", &r_segBestIsPU);
  r->Branch("segPurityTrkBest", &r_segPurityTrkBest);
  r->Branch("segMuId", &r_segMuId);
  r->Branch("segMuPurity", &r_segMuPurity);
  r->Branch("segMuShared", &r_segMuShared);
  r->Branch("segMuTruthFrac", &r_segMuTruthFrac);
  r->Branch("segPurityTrkMu", &r_segPurityTrkMu);
  r->Branch("segTruthFracTrkMu", &r_segTruthFracTrkMu);
  r->Branch("segAdNomId", &r_segAdNomId);
  r->Branch("segAdNomPdgId", &r_segAdNomPdgId);
  r->Branch("segAdNomPurity", &r_segAdNomPurity);
  r->Branch("msegKey", &r_msegKey);
  r->Branch("msegSubdet", &r_msegSubdet);
  r->Branch("msegStation", &r_msegStation);
  r->Branch("msegRing", &r_msegRing);
  r->Branch("msegRegion", &r_msegRegion);
  r->Branch("msegChamber", &r_msegChamber);
  r->Branch("msegNRecHits", &r_msegNRecHits);
  r->Branch("msegMask", &r_msegMask);
  r->Branch("msegBestId", &r_msegBestId);
  r->Branch("msegBestPdgId", &r_msegBestPdgId);
  r->Branch("msegBestPurity", &r_msegBestPurity);
  r->Branch("msegBestIsPU", &r_msegBestIsPU);
  r->Branch("msegPurityTrkBest", &r_msegPurityTrkBest);
  r->Branch("msegMuId", &r_msegMuId);
  r->Branch("msegMuPurity", &r_msegMuPurity);
  r->Branch("msegPurityTrkMu", &r_msegPurityTrkMu);
  r->Branch("msegTruthFracTrkMu", &r_msegTruthFracTrkMu);

  auto* g = genTree_;
  g->Branch("genPt", &g_pt, "genPt/F");
  g->Branch("genEta", &g_eta, "genEta/F");
  g->Branch("genPhi", &g_phi, "genPhi/F");
  g->Branch("genId", &g_id, "genId/I");
  g->Branch("pdgId", &g_pdgId, "pdgId/I");
  g->Branch("isSignal", &g_isSignal, "isSignal/I");
  g->Branch("isFromPileup", &g_isFromPileup, "isFromPileup/I");
  g->Branch("motherId", &g_motherId, "motherId/I");
  g->Branch("motherPdgId", &g_motherPdgId, "motherPdgId/I");
  g->Branch("nTrkShared", &g_nTrkShared, "nTrkShared/I");
  g->Branch("nSegShared", &g_nSegShared, "nSegShared/I");
  g->Branch("bestTrkPurity", &g_bestTrkPurity, "bestTrkPurity/F");
  g->Branch("bestSegPurity", &g_bestSegPurity, "bestSegPurity/F");
  g->Branch("cand_index", &c_index);
  g->Branch("cand_pt", &c_pt);
  g->Branch("cand_eta", &c_eta);
  g->Branch("cand_isPFMuon", &c_isPFMuon);
  g->Branch("cand_pfAlgoIsMuon", &c_pfAlgoIsMuon);
  g->Branch("cand_isGlobal", &c_isGlobal);
  g->Branch("cand_trkPurity", &c_trkPurity);
  g->Branch("cand_trkTruthFrac", &c_trkTruthFrac);
  g->Branch("cand_trkIsAdNom", &c_trkIsAdNom);
  g->Branch("cand_segPurity", &c_segPurity);
  g->Branch("cand_segTruthFrac", &c_segTruthFrac);
  g->Branch("cand_segIsAdNom", &c_segIsAdNom);
  g->Branch("cand_me0idCategory", &c_me0idCategory);
  g->Branch("cand_me0idWP", &c_me0idWP);
  g->Branch("cand_me0idScore", &c_me0idScore);
}

ME0TruthNtuplizer::ME0ID ME0TruthNtuplizer::me0idOf(reco::TrackRef const& track, edm::Event const& event) const {
  ME0ID r;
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

void ME0TruthNtuplizer::analyze(edm::Event const& event, edm::EventSetup const&) {
  b_run = event.id().run();
  b_lumi = event.luminosityBlock();
  b_event = event.id().event();

  auto const& graph = event.get(graphToken_);
  const unsigned int nParticles = graph.nParticles();
  auto const muons = event.getHandle(muonsToken_);
  auto const tracks = event.getHandle(tracksToken_);
  auto const segments = event.getHandle(segmentsToken_);
  auto const trkFixed = event.getHandle(trkFixedToken_);
  auto const trkAdNom = event.getHandle(trkAdNomToken_);
  auto const trkAdTight = event.getHandle(trkAdTightToken_);
  auto const trkT2R = event.getHandle(trkT2RToken_);
  auto const segFixed = event.getHandle(segFixedToken_);
  auto const segAdNom = event.getHandle(segAdNomToken_);
  auto const segT2R = event.getHandle(segT2RToken_);
  const edm::ProductID trackPid = tracks.isValid() ? tracks.id() : edm::ProductID{};
  const edm::ProductID segPid = segments.isValid() ? segments.id() : edm::ProductID{};

  // merged muon segments: usable only if the offsets agree with the merged collection
  auto const msegs = event.getHandle(msegToken_);
  auto const msegOffsets = event.getHandle(msegOffsetsToken_);
  auto const msegFixed = event.getHandle(msegFixedToken_);
  auto const msegT2R = event.getHandle(msegT2RToken_);
  auto const dtSegments = event.getHandle(dtSegmentsToken_);
  auto const cscSegments = event.getHandle(cscSegmentsToken_);
  const bool msegOk = msegs.isValid() && msegOffsets.isValid() && msegOffsets->size() == 4 &&
                      msegOffsets->back() == msegs->size() && msegFixed.isValid();
  if (msegs.isValid() && !msegOk)
    edm::LogWarning("ME0TruthNtuplizer") << "merged muon segments without consistent offsets / maps: mseg* left empty";
  const edm::ProductID dtPid = dtSegments.isValid() ? dtSegments.id() : edm::ProductID{};
  const edm::ProductID cscPid = cscSegments.isValid() ? cscSegments.id() : edm::ProductID{};

  auto pdgIdOf = [&](int id) { return id >= 0 && id < static_cast<int>(nParticles) ? graph.particle(id).pdgId() : 0; };
  auto isMuon = [&](int id) { return std::abs(pdgIdOf(id)) == 13; };

  // purity of a reco object w.r.t. one particle, from its Fixed row
  auto purityWrt = [](auto const* row, int id) {
    Match m;
    for (auto const& e : *row)
      if (static_cast<int>(e.index()) == id) {
        m = {id, 1.f - e.score(), e.sharedEnergy()};
        break;
      }
    return m;
  };
  // truth fraction of a particle covered by one reco object, from the TruthToReco row
  auto truthFracOf = [&](auto const& t2r, int id, unsigned int recoKey) {
    if (id < 0)
      return 0.f;
    for (auto const& e : *rowOf(t2r, id))
      if (e.index() == recoKey)
        return 1.f - e.score();
    return 0.f;
  };
  // best muon of a Fixed row: highest purity, then most shared rechits
  auto bestMuonOf = [&](auto const* row) {
    Match best;
    for (auto const& e : *row) {
      if (!isMuon(e.index()))
        continue;
      const float p = 1.f - e.score();
      if (p > best.purity || (p == best.purity && e.sharedEnergy() > best.shared))
        best = {static_cast<int>(e.index()), p, e.sharedEnergy()};
    }
    return best;
  };
  auto firstOf = [](auto const* row) {
    Match m;
    if (!row->empty())
      m = {static_cast<int>((*row)[0].index()), 1.f - (*row)[0].score(), (*row)[0].sharedEnergy()};
    return m;
  };
  auto parentOf = [&](int id) {
    if (id < 0)
      return -1;
    auto const parents = graph.particle(id).parents();
    return parents.empty() ? -1 : static_cast<int>(parents.front().id());
  };

  // ── tracker muons with ME0 chamber matches ──
  std::vector<Candidate> cands;
  if (muons.isValid()) {
    for (unsigned int i = 0; i < muons->size(); ++i) {
      auto const& mu = (*muons)[i];
      if (!mu.isTrackerMuon() || mu.innerTrack().isNull() || mu.innerTrack().id() != trackPid)
        continue;
      Candidate c{&mu, mu.innerTrack(), mu.isPFMuon(), PFMuonAlgo::isMuon(reco::MuonRef(muons, i)), 0, {}, {}, {}};
      for (auto const& ch : mu.matches()) {
        if (ch.detector() != MuonSubdetId::GEM || GEMDetId(ch.id).station() != 0)
          continue;
        ++c.nME0Chambers;
        for (auto const& s : ch.gemMatches)
          if (s.gemSegmentRef.isNonnull() && s.gemSegmentRef.id() == segPid)
            c.segments.push_back(&s);
      }
      if (c.nME0Chambers == 0)
        continue;
      c.me0id = me0idOf(c.track, event);
      // every segment of every chamber, as an index of the merged collection (the merger
      // appends DT, CSC, GEM in this order, each in key order)
      if (msegOk) {
        auto const& off = *msegOffsets;
        for (auto const& ch : mu.matches()) {
          for (auto const& s : ch.segmentMatches) {
            if (s.dtSegmentRef.isNonnull() && s.dtSegmentRef.id() == dtPid && off[0] + s.dtSegmentRef.key() < off[1])
              c.msegs.emplace_back(off[0] + s.dtSegmentRef.key(), &s);
            else if (s.cscSegmentRef.isNonnull() && s.cscSegmentRef.id() == cscPid &&
                     off[1] + s.cscSegmentRef.key() < off[2])
              c.msegs.emplace_back(off[1] + s.cscSegmentRef.key(), &s);
          }
          for (auto const& s : ch.gemMatches)
            if (s.gemSegmentRef.isNonnull() && s.gemSegmentRef.id() == segPid && off[2] + s.gemSegmentRef.key() < off[3])
              c.msegs.emplace_back(off[2] + s.gemSegmentRef.key(), &s);
        }
      }
      cands.push_back(std::move(c));
    }
  }

  for (unsigned int ic = 0; ic < cands.size(); ++ic) {
    auto const& c = cands[ic];
    auto const& mu = *c.muon;
    const unsigned int tk = c.track.key();
    auto const* fixedRow = rowOf(trkFixed, tk);

    r_index = ic;
    r_pt = mu.pt();
    r_eta = mu.eta();
    r_phi = mu.phi();
    r_charge = mu.charge();
    r_isGlobal = mu.isGlobalMuon();
    r_isPFMuon = c.isPFMuon;
    r_pfAlgoIsMuon = c.pfAlgoIsMuon;
    r_nME0Chambers = c.nME0Chambers;
    r_nME0Segs = c.segments.size();
    r_me0id = c.me0id;

    // rechits of the track as the associator counts them: one per DetId
    {
      const auto hits = truth::recoHits(*c.track);
      std::unordered_set<uint32_t> ids;
      for (auto const& h : hits)
        ids.insert(h.detId);
      r_trkNHits = ids.size();
    }
    const Match best = firstOf(fixedRow);
    r_trkBestId = best.id;
    r_trkBestPdgId = pdgIdOf(best.id);
    r_trkBestPurity = best.purity;
    r_trkBestIsSignal = best.id >= 0 ? graph.particle(best.id).isSignal() : 0;
    r_trkBestIsPU = best.id >= 0 ? graph.particle(best.id).isFromPileup() : 0;

    const Match tm = bestMuonOf(fixedRow);
    r_trkMuId = tm.id;
    r_trkMuPdgId = pdgIdOf(tm.id);
    r_trkMuPurity = tm.purity;
    r_trkMuShared = tm.shared;
    r_trkMuTruthFrac = truthFracOf(trkT2R, tm.id, tk);
    r_trkMuIsSignal = tm.id >= 0 ? graph.particle(tm.id).isSignal() : 0;
    r_trkMuIsPU = tm.id >= 0 ? graph.particle(tm.id).isFromPileup() : 0;
    r_trkMuPt = tm.id >= 0 ? graph.particles()[tm.id].momentum.pt() : -1.f;
    r_trkMuEta = tm.id >= 0 ? graph.particles()[tm.id].momentum.eta() : -9.f;
    r_trkMuParentId = parentOf(tm.id);
    r_trkMuParentPdgId = pdgIdOf(r_trkMuParentId);
    r_trkMuParentPurity = r_trkMuParentId >= 0 ? purityWrt(fixedRow, r_trkMuParentId).purity : 0.f;

    auto adaptive = [&](auto const& h, int& id, int& pdg, float& purity, float& rev) {
      const Match m = firstOf(rowOf(h, tk));
      id = m.id;
      pdg = pdgIdOf(m.id);
      purity = m.purity;
      rev = m.id >= 0 ? 1.f - truthFracOf(trkT2R, m.id, tk) : 1.f;
    };
    adaptive(trkAdNom, r_trkAdNomId, r_trkAdNomPdgId, r_trkAdNomPurity, r_trkAdNomRevScore);
    adaptive(trkAdTight, r_trkAdTightId, r_trkAdTightPdgId, r_trkAdTightPurity, r_trkAdTightRevScore);

    for (auto* v : {&r_segKey, &r_segNRecHits, &r_segMask, &r_segBestId, &r_segBestPdgId, &r_segMuId, &r_segAdNomId,
                    &r_segAdNomPdgId, &r_segBestIsPU})
      v->clear();
    for (auto* v : {&r_segPurityTrkBest, &r_segBestPurity, &r_segMuPurity, &r_segMuShared, &r_segMuTruthFrac, &r_segPurityTrkMu,
                    &r_segTruthFracTrkMu, &r_segAdNomPurity})
      v->clear();
    r_segMaxPurityTrkMu = 0.f;
    r_segMaxPurityAnyMu = 0.f;
    for (auto const* s : c.segments) {
      const unsigned int sk = s->gemSegmentRef.key();
      auto const* srow = rowOf(segFixed, sk);
      const Match sb = firstOf(srow);
      const Match sm = bestMuonOf(srow);
      const Match sa = firstOf(rowOf(segAdNom, sk));
      const float pTrkMu = tm.id >= 0 ? purityWrt(srow, tm.id).purity : 0.f;
      r_segKey.push_back(sk);
      r_segNRecHits.push_back(s->gemSegmentRef->nRecHits());
      r_segMask.push_back(static_cast<int>(s->mask));
      r_segBestId.push_back(sb.id);
      r_segBestPdgId.push_back(pdgIdOf(sb.id));
      r_segBestPurity.push_back(sb.purity);
      r_segBestIsPU.push_back(sb.id >= 0 ? graph.particle(sb.id).isFromPileup() : 0);
      r_segPurityTrkBest.push_back(best.id >= 0 ? purityWrt(srow, best.id).purity : 0.f);
      r_segMuId.push_back(sm.id);
      r_segMuPurity.push_back(sm.purity);
      r_segMuShared.push_back(sm.shared);
      r_segMuTruthFrac.push_back(truthFracOf(segT2R, sm.id, sk));
      r_segPurityTrkMu.push_back(pTrkMu);
      r_segTruthFracTrkMu.push_back(truthFracOf(segT2R, tm.id, sk));
      r_segAdNomId.push_back(sa.id);
      r_segAdNomPdgId.push_back(pdgIdOf(sa.id));
      r_segAdNomPurity.push_back(sa.purity);
      r_segMaxPurityTrkMu = std::max(r_segMaxPurityTrkMu, pTrkMu);
      r_segMaxPurityAnyMu = std::max(r_segMaxPurityAnyMu, sm.purity);
    }

    for (auto* v : {&r_msegKey, &r_msegSubdet, &r_msegStation, &r_msegRing, &r_msegRegion, &r_msegChamber,
                    &r_msegNRecHits, &r_msegMask, &r_msegBestId, &r_msegBestPdgId, &r_msegBestIsPU, &r_msegMuId})
      v->clear();
    for (auto* v :
         {&r_msegBestPurity, &r_msegPurityTrkBest, &r_msegMuPurity, &r_msegPurityTrkMu, &r_msegTruthFracTrkMu})
      v->clear();
    for (auto const& [mk, match] : c.msegs) {
      auto const& seg = (*msegs)[mk];
      const DetId det = seg.geographicalId();
      int subdet = det.subdetId(), station = -1, ring = -99, region = 0, chamber = -1, nRecHits = 0;
      if (subdet == MuonSubdetId::DT) {
        const DTChamberId id(det.rawId());
        station = id.station();
        ring = id.wheel();
        chamber = id.sector();
        if (auto const* dt = dynamic_cast<DTRecSegment4D const*>(&seg)) {
          if (dt->phiSegment())
            nRecHits += dt->phiSegment()->specificRecHits().size();
          if (dt->zSegment())
            nRecHits += dt->zSegment()->specificRecHits().size();
        }
      } else if (subdet == MuonSubdetId::CSC) {
        const CSCDetId id(det.rawId());
        station = id.station();
        ring = id.ring();
        region = id.endcap() == 1 ? 1 : -1;
        chamber = id.chamber();
        if (auto const* csc = dynamic_cast<CSCSegment const*>(&seg))
          nRecHits = csc->nRecHits();
      } else if (subdet == MuonSubdetId::GEM) {
        const GEMDetId id(det.rawId());
        station = id.station();
        ring = id.ring();
        region = id.region();
        chamber = id.chamber();
        if (auto const* gem = dynamic_cast<GEMSegment const*>(&seg))
          nRecHits = gem->nRecHits();
      }
      auto const* mrow = rowOf(msegFixed, mk);
      const Match mb = firstOf(mrow);
      const Match mm = bestMuonOf(mrow);
      r_msegKey.push_back(mk);
      r_msegSubdet.push_back(subdet);
      r_msegStation.push_back(station);
      r_msegRing.push_back(ring);
      r_msegRegion.push_back(region);
      r_msegChamber.push_back(chamber);
      r_msegNRecHits.push_back(nRecHits);
      r_msegMask.push_back(static_cast<int>(match->mask));
      r_msegBestId.push_back(mb.id);
      r_msegBestPdgId.push_back(pdgIdOf(mb.id));
      r_msegBestPurity.push_back(mb.purity);
      r_msegBestIsPU.push_back(mb.id >= 0 ? graph.particle(mb.id).isFromPileup() : 0);
      r_msegPurityTrkBest.push_back(best.id >= 0 ? purityWrt(mrow, best.id).purity : 0.f);
      r_msegMuId.push_back(mm.id);
      r_msegMuPurity.push_back(mm.purity);
      r_msegPurityTrkMu.push_back(tm.id >= 0 ? purityWrt(mrow, tm.id).purity : 0.f);
      r_msegTruthFracTrkMu.push_back(truthFracOf(msegT2R, tm.id, mk));
    }
    recoTree_->Fill();
  }

  // ── truth muons ──
  for (unsigned int id = 0; id < nParticles; ++id) {
    if (!isMuon(id))
      continue;
    auto const& p4 = graph.particles()[id].momentum;
    if (p4.pt() < muonMinPt_ || std::abs(p4.eta()) < genMinAbsEta_ || std::abs(p4.eta()) > genMaxAbsEta_)
      continue;
    auto const particle = graph.particle(id);
    g_pt = p4.pt();
    g_eta = p4.eta();
    g_phi = p4.phi();
    g_id = id;
    g_pdgId = particle.pdgId();
    g_isSignal = particle.isSignal();
    g_isFromPileup = particle.isFromPileup();
    g_motherId = parentOf(id);
    g_motherPdgId = pdgIdOf(g_motherId);

    auto const* trkRow = rowOf(trkT2R, id);
    auto const* segRow = rowOf(segT2R, id);
    g_nTrkShared = trkRow->size();
    g_nSegShared = segRow->size();
    g_bestTrkPurity = 0.f;
    for (auto const& e : *trkRow)
      g_bestTrkPurity = std::max(g_bestTrkPurity, purityWrt(rowOf(trkFixed, e.index()), id).purity);
    g_bestSegPurity = 0.f;
    for (auto const& e : *segRow)
      g_bestSegPurity = std::max(g_bestSegPurity, purityWrt(rowOf(segFixed, e.index()), id).purity);

    for (auto* v : {&c_index, &c_isPFMuon, &c_pfAlgoIsMuon, &c_isGlobal, &c_trkIsAdNom, &c_segIsAdNom,
                    &c_me0idCategory, &c_me0idWP})
      v->clear();
    for (auto* v : {&c_pt, &c_eta, &c_trkPurity, &c_trkTruthFrac, &c_segPurity, &c_segTruthFrac, &c_me0idScore})
      v->clear();
    for (unsigned int ic = 0; ic < cands.size(); ++ic) {
      auto const& c = cands[ic];
      const unsigned int tk = c.track.key();
      const Match mt = purityWrt(rowOf(trkFixed, tk), id);
      // the segment of the candidate with the highest purity w.r.t. this muon
      Match ms;
      unsigned int msKey = 0;
      bool segAd = false;
      for (auto const* s : c.segments) {
        const unsigned int sk = s->gemSegmentRef.key();
        const Match m = purityWrt(rowOf(segFixed, sk), id);
        if (m.id >= 0 && (ms.id < 0 || m.purity > ms.purity)) {
          ms = m;
          msKey = sk;
        }
        segAd = segAd || firstOf(rowOf(segAdNom, sk)).id == static_cast<int>(id);
      }
      if (mt.id < 0 && ms.id < 0)
        continue;
      c_index.push_back(ic);
      c_pt.push_back(c.muon->pt());
      c_eta.push_back(c.muon->eta());
      c_isPFMuon.push_back(c.isPFMuon);
      c_pfAlgoIsMuon.push_back(c.pfAlgoIsMuon);
      c_isGlobal.push_back(c.muon->isGlobalMuon());
      c_trkPurity.push_back(mt.purity);
      c_trkTruthFrac.push_back(truthFracOf(trkT2R, id, tk));
      c_trkIsAdNom.push_back(firstOf(rowOf(trkAdNom, tk)).id == static_cast<int>(id));
      c_segPurity.push_back(ms.purity);
      c_segTruthFrac.push_back(ms.id >= 0 ? truthFracOf(segT2R, id, msKey) : 0.f);
      c_segIsAdNom.push_back(segAd);
      c_me0idCategory.push_back(c.me0id.category);
      c_me0idWP.push_back(c.me0id.wp);
      c_me0idScore.push_back(c.me0id.score);
    }
    genTree_->Fill();
  }
}

void ME0TruthNtuplizer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<double>("muonMinPt", 0.5);
  desc.add<double>("genMinAbsEta", 1.5);
  desc.add<double>("genMaxAbsEta", 3.2);
  desc.add<edm::InputTag>("src", edm::InputTag("truthLogicalGraphProducer"));
  desc.add<edm::InputTag>("muons", edm::InputTag("muons"));
  desc.add<edm::InputTag>("tracks", edm::InputTag("generalTracks"));
  desc.add<edm::InputTag>("gemSegments", edm::InputTag("gemSegments"));
  const std::string trk = "allTrackToTruthBranchAssociators", seg = "allGEMSegmentToTruthBranchAssociators";
  desc.add<edm::InputTag>("trackRecoToTruthFixed", edm::InputTag(trk, "generalTracksRecoToTruthFixed"));
  desc.add<edm::InputTag>("trackRecoToTruthAdaptiveNominal",
                          edm::InputTag(trk, "generalTracksRecoToTruthAdaptiveNominal"));
  desc.add<edm::InputTag>("trackRecoToTruthAdaptiveTight", edm::InputTag(trk, "generalTracksRecoToTruthAdaptiveTight"));
  desc.add<edm::InputTag>("trackTruthToReco", edm::InputTag(trk, "generalTracksTruthToReco"));
  desc.add<edm::InputTag>("segmentRecoToTruthFixed", edm::InputTag(seg, "gemSegmentsRecoToTruthFixed"));
  desc.add<edm::InputTag>("segmentRecoToTruthAdaptiveNominal",
                          edm::InputTag(seg, "gemSegmentsRecoToTruthAdaptiveNominal"));
  desc.add<edm::InputTag>("segmentTruthToReco", edm::InputTag(seg, "gemSegmentsTruthToReco"));
  desc.add<edm::InputTag>("me0idCategory", edm::InputTag("ticlCandidate", "muonIDCategory"));
  desc.add<edm::InputTag>("me0idAccepted", edm::InputTag("ticlCandidate", "muonIDAccepted"));
  desc.add<edm::InputTag>("me0idScore", edm::InputTag("ticlCandidate", "muonIDScore"));
  desc.add<edm::InputTag>("me0idWP", edm::InputTag("ticlCandidate", "muonIDWP"));
  desc.add<edm::InputTag>("me0idKFNValidHits", edm::InputTag("ticlCandidate", "muonIDKFNValidHits"));
  const std::string mseg = "allMuonSegmentToTruthBranchAssociators";
  desc.add<edm::InputTag>("dtSegments", edm::InputTag("dt4DSegments"));
  desc.add<edm::InputTag>("cscSegments", edm::InputTag("cscSegments"));
  desc.add<edm::InputTag>("muonSegments", edm::InputTag("muonSegmentMerger"));
  desc.add<edm::InputTag>("muonSegmentOffsets", edm::InputTag("muonSegmentMerger", "offsets"));
  desc.add<edm::InputTag>("muonSegmentRecoToTruthFixed", edm::InputTag(mseg, "muonSegmentMergerRecoToTruthFixed"));
  desc.add<edm::InputTag>("muonSegmentTruthToReco", edm::InputTag(mseg, "muonSegmentMergerTruthToReco"));
  descriptions.add("me0TruthNtuplizer", desc);
}

DEFINE_FWK_MODULE(ME0TruthNtuplizer);
