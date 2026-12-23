#include "MuonInterpretationAlgo.h"

#include "DataFormats/Math/interface/deltaR.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"

#include <algorithm>

// v0 of the Muon-POG HGCAL muon interpretation. It captures the architecture (point the
// track into HGCAL, collect the tracksters around the trajectory, require a MIP / not-
// energetic signature, and consume the MIP tracksters) with a rule-based decision as a
// placeholder for the neural network. TODOs marked below are the upgrade path:
//   - replace the direction-based association with full track propagation to the HGCAL
//     layers (as GeneralInterpretationAlgo does) and per-layer layer-cluster collection;
//   - run the ONNX muon-ID network over those layer clusters (onnx_model_path_).

using namespace ticl;

MuonInterpretationAlgo::MuonInterpretationAlgo(const edm::ParameterSet &conf, edm::ConsumesCollector iC)
    : TICLInterpretationAlgoBase(conf, iC),
      delta_tk_ts_(conf.getParameter<double>("delta_tk_ts")),
      mip_energy_max_(conf.getParameter<double>("mip_energy_max")),
      onnx_model_path_(conf.getParameter<std::string>("onnx_model_path")),
      hgcons_(nullptr),
      apply_kf_id_(conf.getParameter<bool>("apply_kf_id")),
      kf_min_valid_hits_(conf.getParameter<int>("kf_min_valid_hits")) {
  if (apply_kf_id_) {
    kf_tracks_token_ = iC.consumes<std::vector<reco::Track>>(conf.getParameter<edm::InputTag>("kf_tracks"));
    kf_seed_ids_token_ = iC.consumes<std::vector<int>>(conf.getParameter<edm::InputTag>("kf_seeding_track_ids"));
  }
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
  // TODO: when onnx_model_path_ is set, run the muon-ID network over the surrounding
  // layer clusters and use its score here. Until then, the Muon-POG "not energetic"
  // requirement is the decision: a muon deposits a MIP, so the tracksters around its
  // trajectory carry little energy.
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

  // Kalman Filter muon ID inputs: the index of the KF track seeded by each track (-1: none).
  // HGCSeedingTrackIds gives the seeding track of each KF track; if a track seeded more than
  // one KF track, the first one is kept.
  const std::vector<reco::Track> *kfTracks = nullptr;
  std::vector<int> kfOfTrack;
  if (apply_kf_id_) {
    kfTracks = &input.ev.get(kf_tracks_token_);
    const auto &seedIds = input.ev.get(kf_seed_ids_token_);
    kfOfTrack.assign(tracks.size(), -1);
    for (size_t iKf = 0; iKf < std::min(seedIds.size(), kfTracks->size()); ++iKf) {
      const int iSeed = seedIds[iKf];
      if (iSeed >= 0 && static_cast<size_t>(iSeed) < tracks.size() && kfOfTrack[iSeed] < 0)
        kfOfTrack[iSeed] = static_cast<int>(iKf);
    }
  }

  for (size_t iTrack = 0; iTrack < tracks.size(); ++iTrack) {
    if (!maskTracks[iTrack])
      continue;
    const auto &tk = tracks[iTrack];
    // TODO: propagate the track to the HGCAL layers; here we use the outer track
    // direction (or the momentum direction) as the HGCAL entry direction, which is a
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

    // Muon decision: the Kalman Filter muon ID (valid HGCAL hits of the KF track seeded by
    // the track) when enabled, otherwise the rule-based MIP / not-energetic test.
    bool isMuon = mipLike;
    if (apply_kf_id_) {
      // valid HGCAL hits of the KF track, from the rechits of its TrackExtra
      // (-1: no KF track, or its rechits are not available)
      int nValid = -1;
      const int iKf = kfOfTrack[iTrack];
      if (iKf >= 0) {
        const reco::Track &kfTrack = (*kfTracks)[iKf];
        if (kfTrack.extra().isAvailable() && kfTrack.extra()->recHitsOk()) {
          nValid = 0;
          for (auto it = kfTrack.recHitsBegin(); it != kfTrack.recHitsEnd(); ++it)
            nValid += (*it)->isValid() ? 1 : 0;
        }
      }
      isMuon = nValid >= kf_min_valid_hits_;
    }

    if (!isMuon) {
      // Trajectory points to a shower: this is not a muon. Flag it so the producer
      // routes it to the general interpretation instead of building a muon candidate.
      resultCandidate[iTrack] = kMuonRejected;
      continue;
    }
    if (!mipLike) {
      // Muon (KF ID) with an energetic deposit around it, e.g. in a jet: the tracksters
      // are left to the general interpretation, track-only muon candidate.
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
  desc.add<std::string>("onnx_model_path", "")
      ->setComment("ONNX muon-ID model; empty falls back to the rule-based MIP test.");
  desc.add<bool>("apply_kf_id", false)
      ->setComment("Muon ID with the HGCAL Kalman Filter track seeded by the track; false: the rule-based MIP test.");
  desc.add<int>("kf_min_valid_hits", 40)->setComment("Min valid HGCAL hits of the Kalman Filter track for a muon.");
  desc.add<edm::InputTag>("kf_tracks", edm::InputTag("ticlTrackstersKalmanFilter", "HGCALTracks"));
  desc.add<edm::InputTag>("kf_seeding_track_ids", edm::InputTag("ticlTrackstersKalmanFilter", "HGCSeedingTrackIds"));
  TICLInterpretationAlgoBase::fillPSetDescription(desc);
}
