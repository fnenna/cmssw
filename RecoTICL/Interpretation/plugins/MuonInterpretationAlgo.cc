#include "MuonInterpretationAlgo.h"

#include <cmath>
#include <limits>

#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/MuonReco/interface/Muon.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "PhysicsTools/ONNXRuntime/interface/ONNXRuntime.h"

#include "ME0MuonIDFeatures.h"

using namespace ticl;

MuonInterpretationAlgo::MuonInterpretationAlgo(const edm::ParameterSet &conf, edm::ConsumesCollector iC)
    : TICLInterpretationAlgoBase(conf, iC),
      delta_tk_ts_(conf.getParameter<double>("delta_tk_ts")),
      mip_energy_max_(conf.getParameter<double>("mip_energy_max")),
      id_min_abs_eta_(conf.getParameter<double>("id_min_abs_eta")),
      onnx_model_path_(conf.getParameter<std::string>("onnx_model_path")),
      me0id_max_abs_eta_(conf.getParameter<double>("me0id_max_abs_eta")),
      kf_min_valid_hits_(conf.getParameter<int>("kf_min_valid_hits")),
      me0id_threshold_(-1.),
      me0id_medium_threshold_(conf.getParameter<double>("me0id_medium_threshold")),
      me0id_tight_threshold_(conf.getParameter<double>("me0id_tight_threshold")),
      hgcons_(nullptr) {
  if (onnx_model_path_.empty())
    return;
  const auto wp = conf.getParameter<std::string>("me0id_wp");
  if (wp == "Medium")
    me0id_threshold_ = me0id_medium_threshold_;
  else if (wp == "Tight")
    me0id_threshold_ = me0id_tight_threshold_;
  else if (wp != "Loose")
    throw cms::Exception("Configuration") << "MuonInterpretationAlgo: me0id_wp must be Loose, Medium or Tight, not "
                                          << wp;
  onnx_ = std::make_unique<cms::Ort::ONNXRuntime>(edm::FileInPath(onnx_model_path_).fullPath());
  muons_token_ = iC.consumes<reco::MuonCollection>(conf.getParameter<edm::InputTag>("muons"));
  kf_tracks_token_ = iC.consumes<std::vector<reco::Track>>(conf.getParameter<edm::InputTag>("kf_tracks"));
  kf_seed_ids_token_ = iC.consumes<std::vector<int>>(conf.getParameter<edm::InputTag>("kf_seeding_track_ids"));
  gem_geom_token_ = iC.esConsumes<GEMGeometry, MuonGeometryRecord>();
  edm::LogInfo("MuonInterpretationAlgo") << "ME0 muon ID: model " << onnx_model_path_ << ", working point " << wp
                                         << " (BDT threshold " << me0id_threshold_ << "), KF valid hits >= "
                                         << kf_min_valid_hits_;
}

MuonInterpretationAlgo::~MuonInterpretationAlgo() {}

void MuonInterpretationAlgo::initialize(const HGCalDDDConstants *hgcons,
                                        const ticlgeom::Tools rhtools,
                                        const edm::ESHandle<MagneticField> bfieldH,
                                        const edm::ESHandle<Propagator> propH) {
  hgcons_ = hgcons;
  rhtools_ = rhtools;
  bfield_ = bfieldH;
  propagator_ = propH;
}

bool MuonInterpretationAlgo::isMuonLike(double nearbyEnergy, unsigned /*nNearbyTracksters*/) const {
  return nearbyEnergy < mip_energy_max_;
}

void MuonInterpretationAlgo::makeCandidates(const Inputs &input,
                                            edm::Handle<MtdHostCollection> /*inputTiming_h*/,
                                            std::vector<Trackster> &resultTracksters,
                                            std::vector<int> &resultCandidate,
                                            std::vector<bool> &maskedTracksters,
                                            std::vector<std::vector<unsigned int>> &linkedResultTracksters) {
  const auto &tracks = *input.tracksHandle;
  const auto &maskTracks = input.maskedTracks;
  const auto &tracksters = input.tracksters;
  if (maskedTracksters.size() < tracksters.size())
    maskedTracksters.resize(tracksters.size(), false);

  // per-track muon-ID record of this event
  idInfo_.category.assign(tracks.size(), kNotRouted);
  idInfo_.accepted.assign(tracks.size(), -1);
  idInfo_.score.assign(tracks.size(), -1.f);
  idInfo_.wp.assign(tracks.size(), kNoWP);
  idInfo_.kfNValidHits.assign(tracks.size(), -1);

  // ── ME0 muon ID inputs, once per event ──
  const reco::MuonCollection *muons = nullptr;
  const std::vector<reco::Track> *kfTracks = nullptr;
  const GEMGeometry *gemGeom = nullptr;
  std::vector<int> muonOfTrack, kfOfTrack;
  if (onnx_) {
    const auto muons_h = input.ev.getHandle(muons_token_);
    muons = muons_h.product();
    kfTracks = &input.ev.get(kf_tracks_token_);
    const auto &seedIds = input.ev.get(kf_seed_ids_token_);
    gemGeom = &input.es.getData(gem_geom_token_);
    // the first muon of each track (as PFMuonAlgo::muAssocToTrack and TICLCandidateProducer)
    muonOfTrack.assign(tracks.size(), -1);
    for (unsigned iMu = 0; iMu < muons->size(); ++iMu) {
      const reco::TrackRef &trk = (*muons)[iMu].track();
      if (trk.isNonnull() && trk.id() == input.tracksHandle.id() && trk.key() < tracks.size() &&
          muonOfTrack[trk.key()] < 0)
        muonOfTrack[trk.key()] = static_cast<int>(iMu);
    }
    // the first KF track seeded by each track (HGCSeedingTrackIds: index of the seeding track)
    kfOfTrack.assign(tracks.size(), -1);
    for (unsigned iKf = 0; iKf < seedIds.size() && iKf < kfTracks->size(); ++iKf) {
      const int iSeed = seedIds[iKf];
      if (iSeed >= 0 && static_cast<unsigned>(iSeed) < tracks.size() && kfOfTrack[iSeed] < 0)
        kfOfTrack[iSeed] = static_cast<int>(iKf);
    }
  }

  for (size_t iTrack = 0; iTrack < tracks.size(); ++iTrack) {
    if (!maskTracks[iTrack])
      continue;
    const auto &tk = tracks[iTrack];
    // Outer track direction (or the momentum direction) as the HGCAL entry direction, a
    // good approximation for a minimally-bending muon.
    const auto dir = tk.outerOk() ? tk.outerMomentum() : tk.momentum();
    const double tkEta = dir.eta();
    const double tkPhi = dir.phi();

    // Collect the tracksters whose barycenter lies within the (eta,phi) window around
    // the trajectory, and sum their raw energy (the "is it energetic?" measure).
    std::vector<unsigned> nearby;
    double nearbyEnergy = 0.;
    for (unsigned iTs = 0; iTs < tracksters.size(); ++iTs) {
      if (maskedTracksters[iTs])
        continue;
      const auto &bary = tracksters[iTs].barycenter();
      if (bary.eta() * tkEta < 0.)  // same endcap
        continue;
      if (reco::deltaR(bary.eta(), bary.phi(), tkEta, tkPhi) < delta_tk_ts_) {
        nearby.push_back(iTs);
        nearbyEnergy += tracksters[iTs].raw_energy();
      }
    }
    const bool mipLike = isMuonLike(nearbyEnergy, nearby.size());

    const double absEta = std::abs(tk.eta());
    idInfo_.category[iTrack] = kAcceptedLowEta;
    idInfo_.accepted[iTrack] = 1;
    if (absEta >= id_min_abs_eta_) {
      bool isMuon = mipLike;  // rule-based test, unless the ME0 muon ID applies
      idInfo_.category[iTrack] = kMIPRule;
      const int iMu = onnx_ ? muonOfTrack[iTrack] : -1;
      if (iMu >= 0 && absEta < me0id_max_abs_eta_ && (*muons)[iMu].isTrackerMuon() &&
          me0id::hasME0Match((*muons)[iMu])) {
        // ME0 candidate: Loose (KF track hits), then the BDT score
        idInfo_.category[iTrack] = kME0ID;
        const int iKf = kfOfTrack[iTrack];
        const reco::Track *kf = iKf >= 0 ? &(*kfTracks)[iKf] : nullptr;
        const int nValid = kf ? me0id::kfNValidHits(*kf) : -1;
        const bool passLoose = nValid >= kf_min_valid_hits_;
        isMuon = passLoose;
        idInfo_.kfNValidHits[iTrack] = nValid;
        idInfo_.wp[iTrack] = passLoose ? kLoose : kFailLoose;
        float score = -1.f;
        // the score is evaluated for every Loose candidate (also with the Loose WP, for the
        // analysis record); the threshold is applied only for Medium / Tight
        if (passLoose) {
          const me0id::Inputs fin{tk,
                                  (*muons)[iMu],
                                  kf,
                                  tracksters,
                                  input.layerClusters,
                                  rhtools_,
                                  *gemGeom,
                                  *propagator_,
                                  *bfield_,
                                  delta_tk_ts_};
          const me0id::Result res = me0id::compute(fin);
          cms::Ort::FloatArrays in(1, std::vector<float>(res.features.begin(), res.features.end()));
          const auto out = onnx_->run({"input"}, in, {{1, static_cast<int64_t>(me0id::kNFeatures)}}, {"probabilities"}, 1);
          score = out[0][1];  // column 1: muon probability
          idInfo_.score[iTrack] = score;
          if (score >= me0id_tight_threshold_)
            idInfo_.wp[iTrack] = kTight;
          else if (score >= me0id_medium_threshold_)
            idInfo_.wp[iTrack] = kMedium;
          if (me0id_threshold_ >= 0.)
            isMuon = score >= me0id_threshold_;
        }
        LogDebug("MuonInterpretationAlgo") << "ME0 candidate track " << iTrack << " pt " << tk.pt() << " eta "
                                           << tk.eta() << ": KF valid hits " << nValid << ", BDT score " << score
                                           << " -> " << (isMuon ? "muon" : "rejected");
      }
      if (!isMuon) {
        // Not a muon: flag it so the producer routes it to the general interpretation
        // instead of building a muon candidate.
        resultCandidate[iTrack] = kMuonRejected;
        idInfo_.accepted[iTrack] = 0;
        continue;
      }
    }
    if (!mipLike) {
      // Muon with an energetic deposit around it (e.g. a muon in a jet): do not consume
      // those tracksters, they are left to the general interpretation. Track-only muon.
      resultCandidate[iTrack] = -1;
      continue;
    }

    // Muon: consume the MIP tracksters (mask them) and merge them into one trackster so
    // the producer can attach it to the muon candidate; the candidate energy itself is
    // taken from the track momentum by the producer.
    if (!nearby.empty()) {
      Trackster muonTrackster;
      for (unsigned iTs : nearby) {
        muonTrackster.mergeTracksters(tracksters[iTs]);
        maskedTracksters[iTs] = true;
      }
      resultCandidate[iTrack] = static_cast<int>(resultTracksters.size());
      resultTracksters.push_back(muonTrackster);
      linkedResultTracksters.push_back(std::move(nearby));
    } else {
      resultCandidate[iTrack] = -1;  // muon with no HGCAL deposit: track-only candidate
    }
  }
}

void MuonInterpretationAlgo::fillPSetDescription(edm::ParameterSetDescription &desc) {
  desc.add<double>("delta_tk_ts", 0.1)->setComment("(eta,phi) window to collect tracksters around the trajectory.");
  desc.add<double>("mip_energy_max", 10.0)
      ->setComment("Max summed raw energy [GeV] around the trajectory for a MIP-like (muon) signature.");
  desc.add<double>("id_min_abs_eta", 2.3)
      ->setComment("The muon ID is applied for |eta| >= id_min_abs_eta; below it the muons are accepted as they are.");
  desc.add<std::string>("onnx_model_path", "")
      ->setComment("ME0 muon-ID BDT (ONNX, edm::FileInPath); empty: the rule-based MIP test for every track.");
  desc.add<std::string>("me0id_wp", "Medium")->setComment("ME0 muon-ID working point applied: Loose, Medium or Tight.");
  desc.add<double>("me0id_medium_threshold", 0.3487141728401184)->setComment("BDT threshold of the Medium WP.");
  desc.add<double>("me0id_tight_threshold", 0.6652679443359375)->setComment("BDT threshold of the Tight WP.");
  desc.add<int>("kf_min_valid_hits", 40)->setComment("Loose: valid HGCAL hits of the Kalman Filter track.");
  desc.add<double>("me0id_max_abs_eta", 2.85)->setComment("ME0 muon-ID candidates: |eta| < me0id_max_abs_eta.");
  desc.add<edm::InputTag>("muons", edm::InputTag("muons1stStep"));
  desc.add<edm::InputTag>("kf_tracks", edm::InputTag("ticlTrackstersKalmanFilter", "HGCALTracks"));
  desc.add<edm::InputTag>("kf_seeding_track_ids", edm::InputTag("ticlTrackstersKalmanFilter", "HGCSeedingTrackIds"));
  TICLInterpretationAlgoBase::fillPSetDescription(desc);
}
