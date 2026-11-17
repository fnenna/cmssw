/**
 *  See header file for a description of this class.
 *
 *
 *  \author A. Vitelli - INFN Torino, V.Palichik
 *  \author porting  R. Bellan
 *
 */
#include "RecoMuon/TrackingTools/interface/MuonSeedFromRecHits.h"

#include "RecoMuon/TransientTrackingRecHit/interface/MuonTransientTrackingRecHit.h"

#include "RecoMuon/TrackingTools/interface/MuonPatternRecoDumper.h"

#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"

#include "TrackingTools/TrajectoryState/interface/TrajectoryStateTransform.h"
#include "TrackingTools/DetLayers/interface/DetLayer.h"

#include "DataFormats/TrajectoryState/interface/PTrajectoryStateOnDet.h"
#include "DataFormats/Common/interface/OwnVector.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"

#include "gsl/gsl_statistics.h"

using namespace std;

template <class T>
T sqr(const T& t) {
  return t * t;
}

MuonSeedFromRecHits::MuonSeedFromRecHits() : theField(nullptr) {}

TrajectorySeed MuonSeedFromRecHits::createSeed(float ptmean, float sptmean, ConstMuonRecHitPointer last) const {
  const std::string metname = "Muon|RecoMuon|MuonSeedFromRecHits";

  MuonPatternRecoDumper debug;

  // FIXME: put it into a parameter set!
  double theMinMomentum = 3.0;
  int charge = std::copysign(1, ptmean);

  // Minimal pt
  if (fabs(ptmean) < theMinMomentum)
    ptmean = theMinMomentum * charge;

  AlgebraicVector t(4);
  AlgebraicSymMatrix mat(5, 0);

  // GE0 single-segment seed (the only seeds made of a GEM segment): its momentum direction and
  // q/p error are built differently below
  const bool isGE0 = last->isGEM();

  // Fill the LocalTrajectoryParameters
  LocalPoint segPos = last->localPosition();
  GlobalVector mom = last->globalPosition() - GlobalPoint();
  GlobalVector polar(GlobalVector::Spherical(mom.theta(), last->globalDirection().phi(), 1.));
  const LocalVector segDir = last->localDirection();
  if (isGE0 && segDir.z() != 0.) {
    // The phi of the GE0 segment direction is not usable: the segment measures the slope along
    // the strips' measurement coordinate (local x, the bending), but not the radial one (local y,
    // eta partitions of several cm and a few cm of lever arm: dy/dz is ~0 when all the hits are
    // in one partition). Use the measured local dx/dz and take dy/dz from the direction pointing
    // to the interaction point.
    const LocalVector pointing = last->det()->toLocal(mom);
    const LocalVector dir(segDir.x() / segDir.z() * pointing.z(), pointing.y(), pointing.z());
    polar = last->det()->toGlobal(dir);
  }
  polar *= fabs(ptmean) / polar.perp();
  LocalVector segDirFromPos = last->det()->toLocal(polar);

  LocalTrajectoryParameters param(segPos, segDirFromPos, charge);

  // this perform H.T() * parErr * H, which is the projection of the
  // the measurement error (rechit rf) to the state error (TSOS rf)
  // Legenda:
  // H => is the 4x5 projection matrix
  // parError the 4x4 parameter error matrix of the RecHit

  // LogTrace(metname) << "Projection matrix:\n" << last->projectionMatrix();
  // LogTrace(metname) << "Error matrix:\n" << last->parametersError();

  mat = last->parametersError().similarityT(last->projectionMatrix());

  float p_err = sqr(sptmean / (ptmean * ptmean));
  // The first state parameter is q/p, not q/pT: sigma(q/p) = sin(theta) * sigma(pT) / pT^2.
  // Corrected for GE0 only (at |eta| ~ 2.6 the pT error would be inflated by ~cosh(eta) ~ 7)
  if (isGE0)
    p_err *= sqr(std::sin(polar.theta()));
  mat[0][0] = p_err;

  LocalTrajectoryError error(asSMatrix<5>(mat));

  // Create the TrajectoryStateOnSurface
  TrajectoryStateOnSurface tsos(param, error, last->det()->surface(), theField);

  // The following LogTraces must be moved somewhere else (StandAloneTrajectoryBuilder)
  // Here the TSOS does not have the magnetic field set, so dumpTSOS causes a crash
  // (when LogTrace/LogDebug is activated)
  //LogTrace(metname) << "Trajectory State on Surface before the extrapolation"<<endl;
  //LogTrace(metname) << debug.dumpTSOS(tsos);

  // Take the DetLayer on which relies the rechit
  DetId id = last->geographicalId();
  // Segment layer
  //LogTrace(metname) << "The RecSegment relies on: "<<endl;
  //LogTrace(metname) << debug.dumpMuonId(id);
  //LogTrace(metname) << debug.dumpTSOS(tsos);

  // Transform it in a TrajectoryStateOnSurface

  PTrajectoryStateOnDet const& seedTSOS = trajectoryStateTransform::persistentState(tsos, id.rawId());

  edm::OwnVector<TrackingRecHit> container;
  for (unsigned l = 0; l < theRhits.size(); l++) {
    container.push_back(theRhits[l]->hit()->clone());
  }

  TrajectorySeed theSeed(seedTSOS, container, alongMomentum);

  return theSeed;
}
