#ifndef RecoTICL_Interpretation_ME0MuonIDFeatures_h
#define RecoTICL_Interpretation_ME0MuonIDFeatures_h

// Input variables of the ME0 muon-ID BDT (tracker muon + ME0 segment, after the Loose
// requirement on the HGCAL Kalman Filter track).
//
// The raw values are computed as the branches of MuonAlgoInputNtuplizer (RecoHGCal/MuonAlgoStudies),
// with the same defaults (-999 / -1 when missing), then pre-processed as in the training
// (final_bdt/me0_bdt_final.py, column()):
//   value < -900 -> NaN; for the NEG_NAN variables value < 0 -> NaN; |value| for the ABS variables;
//   non-finite -> NaN. NaN is the "missing" value of the BDT.
// The order of the variables is the order of the model inputs (final_bdt/features.txt).

#include <array>
#include <vector>

#include "DataFormats/CaloRecHit/interface/CaloCluster.h"
#include "DataFormats/Common/interface/MultiSpan.h"
#include "DataFormats/HGCalReco/interface/Trackster.h"
#include "DataFormats/MuonReco/interface/Muon.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "RecoLocalCalo/HGCalRecAlgos/interface/TICLGeomTools.h"

class GEMGeometry;
class MagneticField;
class Propagator;

namespace ticl::me0id {

  constexpr unsigned kNFeatures = 25;
  // model input names, in the input order
  extern const std::array<const char *, kNFeatures> kFeatureNames;

  struct Inputs {
    const reco::Track &track;                       // general track of the candidate
    const reco::Muon &muon;                         // its muon (tracker muon)
    const reco::Track *kfTrack;                     // first HGCAL KF track seeded by the track, nullptr if none
    const edm::MultiSpan<Trackster> &tracksters;    // all the input tracksters (none masked)
    const std::vector<reco::CaloCluster> &layerClusters;
    const ticlgeom::Tools &rhtools;
    const GEMGeometry &gemGeom;
    const Propagator &propagator;                   // PropagatorWithMaterial, alongMomentum
    const MagneticField &bField;
    double coneDR;                                  // trackster cone around the track outer momentum
  };

  struct Result {
    bool hasME0Match = false;                       // GEM station-0 chamber match (me0_has_match)
    int kfNValidHits = -1;                          // valid HGCAL hits of the KF track (-1: no KF track)
    std::array<float, kNFeatures> raw{};            // values as the ntuple branches
    std::array<float, kNFeatures> features{};       // pre-processed model inputs
  };

  // me0_has_match of the ntuplizer: the muon has a GEM station-0 chamber match
  bool hasME0Match(const reco::Muon &muon);

  // valid hits of a KF track (TrackExtra and rechits needed), -1 if not available
  int kfNValidHits(const reco::Track &kf);

  Result compute(const Inputs &in);

}  // namespace ticl::me0id

#endif
