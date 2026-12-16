#ifndef RecoHGCal_TICL_MuonInterpretationAlgo_h
#define RecoHGCal_TICL_MuonInterpretationAlgo_h

// Muon interpretation for TICL candidates. A muon crosses HGCAL as a MIP: it should
// NOT be built from the small calorimetric deposit it leaves (as the general
// interpretation would), but recognised as a muon and built from the track momentum,
// with its MIP tracksters consumed so they do not resurface as neutral candidates.
//
// Decision for each track the producer routes here (global muons for |eta| < 2.3,
// tracker muons beyond):
//   |eta| <  id_min_abs_eta: accepted (global muon);
//   |eta| >= id_min_abs_eta:
//     tracker muon with an ME0 chamber match and |eta| < me0id_max_abs_eta, when the ME0
//     muon-ID BDT is configured (onnx_model_path):
//       Loose  = HGCAL Kalman Filter track of the tracker track with >= kf_min_valid_hits
//                valid hits;
//       Medium / Tight = Loose and BDT score >= threshold (me0id_wp selects the one applied);
//     otherwise: the rule-based MIP / not-energetic test.
// A rejected track is reported with kMuonRejected (the producer routes it to the general
// interpretation). An accepted muon consumes the tracksters around its trajectory only if
// they are MIP-like; otherwise it is a track-only muon and the tracksters are left to the
// general interpretation.

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/Utilities/interface/EDGetToken.h"
#include "FWCore/Utilities/interface/ESGetToken.h"
#include "RecoTICL/Interpretation/interface/TICLInterpretationAlgoBase.h"
#include "DataFormats/MuonReco/interface/MuonFwd.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "Geometry/GEMGeometry/interface/GEMGeometry.h"
#include "Geometry/Records/interface/MuonGeometryRecord.h"

#include <memory>
#include <string>
#include <vector>

namespace cms::Ort {
  class ONNXRuntime;
}

namespace ticl {

  class MuonInterpretationAlgo : public TICLInterpretationAlgoBase<reco::Track> {
  public:
    MuonInterpretationAlgo(const edm::ParameterSet &conf, edm::ConsumesCollector iC);
    ~MuonInterpretationAlgo() override;

    void makeCandidates(const Inputs &input,
                        edm::Handle<MtdHostCollection> inputTiming_h,
                        std::vector<Trackster> &resultTracksters,
                        std::vector<int> &resultCandidate,
                        std::vector<bool> &maskedTracksters,
                        std::vector<std::vector<unsigned int>> &linkedResultTracksters) override;

    void initialize(const HGCalDDDConstants *hgcons,
                    const ticlgeom::Tools rhtools,
                    const edm::ESHandle<MagneticField> bfieldH,
                    const edm::ESHandle<Propagator> propH) override;

    static void fillPSetDescription(edm::ParameterSetDescription &iDesc);

    // Per-track muon-ID record of the last event, indexed like the input track collection
    // (the producer stores it as ValueMaps on the tracks for analysis).
    enum Category { kNotRouted = -1, kAcceptedLowEta = 0, kME0ID = 1, kMIPRule = 2 };
    enum WP { kNoWP = -1, kFailLoose = 0, kLoose = 1, kMedium = 2, kTight = 3 };
    struct MuonIDInfo {
      std::vector<int> category;    // Category
      std::vector<int> accepted;    // -1 not routed here, 0 rejected, 1 accepted as muon
      std::vector<float> score;     // BDT muon probability; -1 if not evaluated
      std::vector<int> wp;          // highest WP passed (WP); kNoWP if not an ME0 candidate
      std::vector<int> kfNValidHits;  // valid HGCAL hits of the KF track; -1 if none / not ME0 candidate
    };
    const MuonIDInfo &muonIDInfo() const { return idInfo_; }

  private:
    // rule-based MIP / not-energetic test: a muon deposits a MIP, so the tracksters
    // around its trajectory carry little energy
    bool isMuonLike(double nearbyEnergy, unsigned nNearbyTracksters) const;

    // (eta,phi) window used to collect tracksters around the track direction.
    const double delta_tk_ts_;
    // Max summed raw energy of the tracksters around the trajectory for a MIP-like
    // (muon) signature; above this the track points to a shower and is not a muon.
    const double mip_energy_max_;
    // The muon ID is applied only to the tracks with |eta| >= id_min_abs_eta_; below it the
    // muons the producer routes here (global muons) are accepted as they are.
    const double id_min_abs_eta_;

    // ── ME0 muon ID (enabled when onnx_model_path_ is not empty) ──
    const std::string onnx_model_path_;
    const double me0id_max_abs_eta_;   // ME0 candidates: |eta| < me0id_max_abs_eta_
    const int kf_min_valid_hits_;      // Loose: valid HGCAL hits of the KF track
    double me0id_threshold_;           // BDT threshold of the working point (-1: Loose only)
    double me0id_medium_threshold_;    // used to fill the WP record, whatever WP is applied
    double me0id_tight_threshold_;
    MuonIDInfo idInfo_;
    std::unique_ptr<cms::Ort::ONNXRuntime> onnx_;
    edm::EDGetTokenT<reco::MuonCollection> muons_token_;
    edm::EDGetTokenT<std::vector<reco::Track>> kf_tracks_token_;
    edm::EDGetTokenT<std::vector<int>> kf_seed_ids_token_;
    edm::ESGetToken<GEMGeometry, MuonGeometryRecord> gem_geom_token_;

    const HGCalDDDConstants *hgcons_;
    ticlgeom::Tools rhtools_;
    edm::ESHandle<MagneticField> bfield_;
    edm::ESHandle<Propagator> propagator_;
  };

}  // namespace ticl

#endif
