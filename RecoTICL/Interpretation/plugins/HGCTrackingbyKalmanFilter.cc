// Author: Mark Matthewman - mark.matthewman@cern.ch
// Date: 05/2022
#include <algorithm>
#include <set>
#include <vector>
#include <typeinfo>

#include "HGCTrackingbyKalmanFilter.h"

#include "DataFormats/TrajectorySeed/interface/PropagationDirection.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackingRecHit/interface/InvalidTrackingRecHit.h"
#include "DataFormats/TrackingRecHit/interface/TrackingRecHit.h"
#include "DataFormats/HGCalReco/interface/HGCTrackingRecHit.h"
#include "DataFormats/TrackCandidate/interface/TrackCandidate.h"

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "FWCore/Framework/interface/EventSetup.h"

#include "Geometry/Records/interface/CaloGeometryRecord.h"
#include "Geometry/CaloGeometry/interface/CaloGeometry.h"
#include "Geometry/CaloGeometry/interface/CaloSubdetectorGeometry.h"
#include "Geometry/HGCalGeometry/interface/HGCalGeometry.h"

#include "RecoLocalCalo/HGCalRecAlgos/interface/RecHitTools.h"

#include "RecoTracker/TransientTrackingRecHit/interface/Traj2TrackHits.h"
//#include "RecoTracker/TrackProducer/src/TrajectoryToResiduals.h"

#include "TrackingTools/GeomPropagators/interface/Propagator.h"
#include "TrackingTools/KalmanUpdators/interface/Chi2MeasurementEstimatorBase.h"
#include "TrackingTools/KalmanUpdators/interface/Chi2MeasurementEstimator.h"
#include "TrackingTools/KalmanUpdators/interface/KFUpdator.h"
#include "TrackingTools/PatternTools/interface/TrajectoryStateUpdator.h"
#include "TrackingTools/PatternTools/interface/TrajMeasLessEstim.h"
#include "TrackingTools/Records/interface/TrackingComponentsRecord.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateOnSurface.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateTransform.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateClosestToBeamLine.h"
#include "TrackingTools/PatternTools/interface/TSCBLBuilderWithPropagator.h"

#include "HGCTracker.h"

using namespace ticl;

template <typename TILES>
HGCTrackingbyKalmanFilter<TILES>::HGCTrackingbyKalmanFilter(const edm::ParameterSet &conf, edm::ConsumesCollector iC)
    : HGCTrackingAlgoBaseT<TILES>(conf, iC),
      caloGeomToken_(iC.esConsumes<CaloGeometry, CaloGeometryRecord>()),
      //tTopoToken_(iC.esConsumes<TrackerTopology, TrackerTopologyRcd>()),
      propName_(conf.getParameter<std::string>("propagator")),
      propNameOppo_(conf.getParameter<std::string>("propagatorOpposite")),
      bfieldtoken_(iC.esConsumes<MagneticField, IdealMagneticFieldRecord>()),
      propagatortoken_(iC.esConsumes<Propagator, TrackingComponentsRecord>(edm::ESInputTag("",propName_))),
      propagatorOppoToken_(iC.esConsumes<Propagator, TrackingComponentsRecord>(edm::ESInputTag("",propNameOppo_))),
      estimatorToken_(iC.esConsumes<Chi2MeasurementEstimatorBase, TrackingComponentsRecord>(edm::ESInputTag("","Chi2"))),
      updatorToken_(iC.esConsumes<TrajectoryStateUpdator, TrackingComponentsRecord>(edm::ESInputTag("","KFUpdator"))),
      //trackToken_(iC.consumes<reco::TrackCollection>(conf.getParameter<edm::InputTag>("tracks"))),
      trajectorySeedToken_(iC.consumes<std::vector<TrajectorySeed>>(conf.getParameter<edm::InputTag>("trajectorySeeds"))),
      globalGeomToken_(iC.esConsumes<GlobalTrackingGeometry, GlobalTrackingGeometryRecord>()),
      hgcalRecHitsEEToken_(iC.consumes<HGCRecHitCollection>(conf.getParameter<edm::InputTag>("HGCEEInput"))),
      hgcalRecHitsFHToken_(iC.consumes<HGCRecHitCollection>(conf.getParameter<edm::InputTag>("HGCFHInput"))),
      hgcalRecHitsBHToken_(iC.consumes<HGCRecHitCollection>(conf.getParameter<edm::InputTag>("HGCBHInput"))),
      diskToken_(iC.esConsumes<HGCDiskGeomDetVector, CaloGeometryRecord>()),
      hgcTrackerToken_(iC.esConsumes<HGCTracker, CaloGeometryRecord>()),
      rescaleFTSError_(conf.getParameter<double>("rescaleFTSError")),
      scaleWindow_(conf.getParameter<double>("scaleWindow")),
      standalonePropagator_(conf.getParameter<bool>("standalonePropagator")),
      doBackwardPropagation_(conf.getParameter<bool>("doBackwardPropagation")),
      doSmoothing_(conf.getParameter<bool>("doSmoothing")),
      geomCacheId_(0)
      {
        const auto& srcTag = conf.getParameter<edm::InputTag>("sourceTracks");
        if (!srcTag.label().empty())
          sourceTracksToken_ = iC.consumes<reco::TrackRefVector>(srcTag);
      };


template <typename TILES>
std::pair<float,float> HGCTrackingbyKalmanFilter<TILES>::covarianceTransform(const TrajectoryStateOnSurface &tsos){
  // Calculates local error in eta-phi of TSOS for propagation step. Used in calculation of size of search window for fast querying.

  // Get Position
  double x = tsos.globalPosition().x();
  double y = tsos.globalPosition().y();
  double z = tsos.globalPosition().z();
  
  // Calculate Jacobian
  AlgebraicMatrix22 theJacobian;
  double sqrt_term = std::sqrt((x*x + y*y) / (z*z) + 1);
  double denom_eta = (x*x + y*y) * (x*x + y*y + z*z);
  theJacobian(0,0) = - (x*z*z * sqrt_term) / denom_eta; // deta_dx
  theJacobian(0,1) = - (y*z*z * sqrt_term) / denom_eta; // deta_dy
  double denom_phi = x*x + y*y;
  theJacobian(1,0) = - y / denom_phi; // dphi_dx
  theJacobian(1,1) = x / denom_phi; // dphi_dy

  // Get covariance in x-y coordinates
  AlgebraicMatrix55 localErrorMatrix = tsos.localError().matrix();
  AlgebraicMatrix22 covMatrixXY;
  covMatrixXY(0,0) = localErrorMatrix(3,3);
  covMatrixXY(0,1) = localErrorMatrix(3,4);
  covMatrixXY(1,0) = localErrorMatrix(3,4);
  covMatrixXY(1,1) = localErrorMatrix(4,4);

  // Transform LocalError from x-y coordinates to eta-phi
  AlgebraicMatrix22 covMatrixEtaPhi = ROOT::Math::Transpose(theJacobian) * covMatrixXY * theJacobian;
  return std::pair<float,float>{covMatrixEtaPhi(0,0),covMatrixEtaPhi(1,1)};
}


template<typename TILES>
template<class Start> 
std::vector<TempTrajectory>
HGCTrackingbyKalmanFilter<TILES>::advanceOneLayer(const Start &start, 
                                              const HGCDiskLayer * diskLayer, 
                                              const TILES &tiles, PropagationDirection direction, 
                                              bool &isSilicon, 
                                              TempTrajectory traj){  

  std::vector<TempTrajectory> ret;

  // Propagate to next disk      
  HGCDiskGeomDet* disk;
  if (diskLayer->first == nullptr){
    disk = diskLayer->second;
    isSilicon = true;
  } else {
    disk = isSilicon? diskLayer->second : diskLayer->first;
  }                                                            
  const Propagator &prop = (direction == alongMomentum ? *propagator_ : *propagatorOppo_);
  TrajectoryStateOnSurface tsos = prop.propagate(start, disk->surface());
  if (!tsos.isValid()){
    return ret; 
  }

  // Find recHits
  int layer = disk->layer();
  std::vector<std::shared_ptr<HGCTrackingRecHit>> hitptrs;
  if (disk->zside() > 0){
    auto lastLayerPerSide = static_cast<int>(rhtools_.lastLayer(false));
    hitptrs = measurements(tsos, tiles, layer+lastLayerPerSide-1);
  }
  else { 
    hitptrs = measurements(tsos, tiles, layer-1);
  }

  // Create Trajectory Measurements for each measurement compatible with the TSOS
  std::vector<TrajectoryMeasurement> meas;
  for(const auto &hitptr : hitptrs){
    if (hitptr->isValid()){
      auto id = static_cast<int32_t>(hitptr->rawId());
      if (rhtools_.isSilicon(id) != isSilicon){
        // Redo propagation if measurement not in same disk as propagated TSOS. Two disks per layer because of silicon-scintillator z-position offset.
        isSilicon = !isSilicon;
        disk = isSilicon? diskLayer->second : diskLayer->first; // Get correct disk for layer
        tsos = prop.propagate(start, disk->surface());
        if (!tsos.isValid()){
          // TODO: The boundaries are defined via the center of the detid which is not correct. Add sidelength of sensor!
          return ret; 
        }
      }
    }

    hitptr->setDet(*disk);
    auto mest_pair = (*estimator_).estimate(tsos,*hitptr);
    if(mest_pair.first){
      meas.emplace_back(tsos,hitptr,mest_pair.second); // Only store measurements that passes chi2 threshold
    }
  }

  // Fill TempTrajectories
  std::sort(meas.begin(), meas.end(),TrajMeasLessEstim());
  for (const TrajectoryMeasurement &tm : meas){
    TrajectoryStateOnSurface updated = updator_->update(tm.forwardPredictedState(),*tm.recHit());
    ret.push_back(traj.foundHits() ? traj: TempTrajectory(traj.direction(),0));
    ret.back().push(TrajectoryMeasurement(tm.forwardPredictedState(),
                                          updated,
                                          tm.recHit(),
                                          tm.estimate()),
                    tm.estimate());
  }

  if (!meas.empty()) return ret;
  auto missing = TrackingRecHit::missing;
  ret.push_back(traj.foundHits()? traj : TempTrajectory(traj.direction(),0));
  ret.back().push(TrajectoryMeasurement(tsos, std::make_shared<InvalidTrackingRecHit>(*disk,missing)));
  auto rawId = ret.back().measurements()[-1].recHit()->rawId();
  // std::cout << "Invalid hit found on layer: " << HGCDiskGeomDet::layerFromRawId(rawId) << std::endl;
  return ret;
}

template <typename TILES>
void HGCTrackingbyKalmanFilter<TILES>::mergeRecHitCollections(std::vector<std::pair<const HGCRecHit*, int>>& recHitCollection,
                                const HGCRecHitCollection& rechitsEE,
                                const HGCRecHitCollection& rechitsFH,
                                const HGCRecHitCollection& rechitsBH) const {
  
  recHitCollection.clear();
  for (const auto& hit : rechitsEE) {
    recHitCollection.emplace_back(&hit,HGCEERecHits);
  }

  for (const auto& hit : rechitsFH) {
    recHitCollection.emplace_back(&hit,HGCHEFRecHits);
  }

  for (const auto& hit : rechitsBH) {
    recHitCollection.emplace_back(&hit,HGCHEBRecHits);
  }
}

template <typename TILES>
std::vector<std::shared_ptr<HGCTrackingRecHit>> HGCTrackingbyKalmanFilter<TILES>::measurements(
      const TrajectoryStateOnSurface &tsos, 
      const TILES &tiles, 
      int layer){
  
  std::vector<std::shared_ptr<HGCTrackingRecHit>> ret;

  // define search window and get bins
  float eta = tsos.globalPosition().eta();
  float phi = tsos.globalPosition().phi();
  std::pair<float,float> localErrorEtaPhi  = covarianceTransform(tsos);
  // TODO: Implement condition that checks if search window scaled with localError contains RecHit. Only increase search window with binSize if none was found instead automatically increasing binSize.
  float etaMin = eta - scaleWindow_*std::max(etaBinSize,localErrorEtaPhi.first);
  float etaMax = eta + scaleWindow_*std::max(etaBinSize,localErrorEtaPhi.first);
  float phiMin = phi - scaleWindow_*std::max(phiBinSize,localErrorEtaPhi.second);
  float phiMax = phi + scaleWindow_*std::max(phiBinSize,localErrorEtaPhi.second);
  auto bins = tiles[layer].searchBoxEtaPhi(etaMin, etaMax, phiMin, phiMax);

  // Iterate search window
  for (int ieta = bins[0]; ieta <= bins[1]; ieta++) {
    auto offset = ieta * nPhiBin;
    for (int phi = bins[2]; phi <= bins[3]; phi++) {
      int iphi = ((phi % nPhiBin + nPhiBin) % nPhiBin);
      if (!tiles[layer][offset + iphi].empty()) {
        for(auto hit: tiles[layer][offset + iphi]) {
          const auto rec = *recHitCollection[hit].first;
          const auto detid = rec.detid();

          GlobalPoint globalpoint = rhtools_.getPosition(detid);
          LocalPoint localpoint = tsos.surface().toLocal(globalpoint);

          // Get Subdet from detid via rhtools


          // 

          auto subdet = detid.subdetId();
          

          edm::Handle<HGCRecHitCollection> alldata;
          int offset = 0;
          switch (recHitCollection[hit].second) {
            case HGCEERecHits: 
              alldata = ee_hits;
              break;
            case HGCHEFRecHits: 
              alldata = fh_hits;
              offset = (*ee_hits).size();
              break;
            case HGCHEBRecHits: 
              alldata = bh_hits;
              offset = (*ee_hits).size() + (*fh_hits).size();
              break;
          }

          bool isSilicon = rhtools_.isSilicon(detid); 

          auto hitptr = std::make_shared<HGCTrackingRecHit>(detid,
                                          edm::Ref<HGCRecHitCollection>(alldata, (hit - offset)),
                                          localpoint,localErrors_.localError(detid));


          ret.push_back(hitptr);
        }
      }
    }
  }
return ret;
}

template <typename TILES>
void HGCTrackingbyKalmanFilter<TILES>::init(
    const edm::Event& ev, const edm::EventSetup& es){

    //Get Calo Geometry
    if (es.get<CaloGeometryRecord>().cacheIdentifier() != geomCacheId_) {
      geomCacheId_ = es.get<CaloGeometryRecord>().cacheIdentifier();
      const CaloGeometry* geom = &es.getData(caloGeomToken_);
      //ttopo = &es.getData(tTopoToken_);
      rhtools_.setGeometry(*geom);
      localErrors_.setGeometry(*geom);
      hgcTracker_ = &es.getData(hgcTrackerToken_);
    } 

    bfield_ = es.getHandle(bfieldtoken_);
    propagator_ = es.getHandle(propagatortoken_);
    propagatorOppo_ = es.getHandle(propagatorOppoToken_);
    estimator_ = es.getHandle(estimatorToken_);
    updator_ = es.getHandle(updatorToken_);

    ev.getByToken(hgcalRecHitsEEToken_, ee_hits);
    ev.getByToken(hgcalRecHitsFHToken_, fh_hits);
    ev.getByToken(hgcalRecHitsBHToken_, bh_hits);
    mergeRecHitCollections(recHitCollection, *ee_hits, *fh_hits, *bh_hits);
}


template <typename TILES>
void HGCTrackingbyKalmanFilter<TILES>::makeTrajectories(
    const typename HGCTrackingAlgoBaseT<TILES>::Inputs &input,
    std::vector<KFHit>& kfhits,
    std::vector<reco::Track>& tracks,
    std::vector<reco::TrackExtra>& trackExtras,
    TrackingRecHitCollection& selHits,
    std::vector<int>& hgcSeedTrackIdx) {
  
  edm::EventSetup const &es = input.es;
  edm::Event const &ev = input.ev;
  init(ev,es);

  const GlobalTrackingGeometry& globalGeom = es.getData(globalGeomToken_);

  const TILES &tiles = input.tiles;
  KFTrajectorySmoother smoother_(*propagator_, *updator_, *estimator_,5, 3);

  using namespace reco;
  TrackingRecHitRefProd rHits = input.ev.template getRefBeforePut<TrackingRecHitCollection>("HGCALTrackingRecHitCollection");
  reco::TrackExtraRefProd ref_trackextras = input.ev.template getRefBeforePut<TrackExtraCollection>("HGCALTrackExtras");

  edm::Handle<std::vector<TrajectorySeed>> trajectorySeeds_h;
  ev.getByToken(trajectorySeedToken_, trajectorySeeds_h);
  const std::vector<TrajectorySeed>& seeds = *trajectorySeeds_h;

  const reco::TrackRefVector* sources = nullptr;
  if (!sourceTracksToken_.isUninitialized())
    sources = &ev.get(sourceTracksToken_);

  if (seeds.empty()){
    edm::LogWarning("HGCTrackingbyKalmanFilter") << "No seeding track found! Exited HGCTrackingbyKalmanFilter!" << std::endl;
    return;
  }

  for (unsigned int iSeed = 0; iSeed < seeds.size(); ++iSeed) {
    const TrajectorySeed& seed = seeds[iSeed];
    const PTrajectoryStateOnDet& pState = seed.startingState();
    const GeomDet* det = globalGeom.idToDet(DetId(pState.detId()));
    TrajectoryStateOnSurface start = trajectoryStateTransform::transientState(pState, &det->surface(), bfield_.product());
    if (!start.isValid())
      continue;
    
    if (rescaleFTSError_!=1){
      // Rescale error of the FTS to account for transition from Tracker to HGCAL
      edm::LogInfo("HGCTrackingbyKalmanFilter") << "Rescaling FTS used to seed HGCAL tracks! Rescaling factor: " << rescaleFTSError_;
      start.rescaleError(rescaleFTSError_);
    }
    const PropagationDirection direction = seed.direction();
    //const PropagationDirection direction = doBackwardPropagation_? oppositeToMomentum : alongMomentum;
    const int zside = start.globalPosition().z() > 0 ? +1 : -1;  // position, not momentum: also correct outside-in

    reco::Track tk;
    if (sources) {
      const reco::TrackRef& src = (*sources)[iSeed];
      tk = *src;
      trackId = src.key();  // index in the source collection, so HGCSeedingTrackIds keeps its meaning
    } else {
      const GlobalPoint x = start.globalPosition();
      const GlobalVector p = start.globalMomentum();
      tk = reco::Track(0., 0., reco::TrackBase::Point(x.x(), x.y(), x.z()),
                       reco::TrackBase::Vector(p.x(), p.y(), p.z()), start.charge(),
                       start.curvilinearError().matrix());
      trackId = iSeed;
    }


    const HGCDiskLayer* layerdisk = hgcTracker_->firstDisk(zside,direction);
    bool isSilicon = true;
    
    // Extrapolate track from the tracker to first layer of HGCAL
    std::vector<TempTrajectory> traj = advanceOneLayer(start, layerdisk,tiles, direction, isSilicon, TempTrajectory(direction,0));
    if (traj.empty()){
      edm::LogWarning("HGCTrackingbyKalmanFilter") << "No valid Trajectory found! Skip track!" << std::endl; 
      trackId++;
      continue;
    }
    std::vector<TempTrajectory> traj_kf;
    traj_kf.push_back(traj.front());

    // Fill KFHit
    auto lm = traj.front().lastMeasurement();
    int layer = layerdisk->second->layer();
    TrajectoryStateOnSurface tsos = standalonePropagator_? lm.predictedState(): lm.updatedState();
    // KFHit *kfhit = new KFHit(tsos, lm.recHit()->geographicalId(), tk, trackId, layer);
    // kfhits.push_back(*kfhit);

    // Loop over all disks to create trajectory
    for(layerdisk = hgcTracker_->nextDisk(layerdisk,direction,isSilicon); layerdisk != nullptr; layerdisk = hgcTracker_->nextDisk(layerdisk,direction,isSilicon)){

      std::vector<TempTrajectory> newcands;
      for(TempTrajectory & cand : traj_kf){
        TrajectoryStateOnSurface start = standalonePropagator_? cand.lastMeasurement().predictedState() : cand.lastMeasurement().updatedState();
        std::vector<TempTrajectory> hisTrajs = advanceOneLayer(start, layerdisk, tiles, direction, isSilicon, cand);
        for(TempTrajectory & t : hisTrajs){
          auto lm = t.lastMeasurement();
          newcands.push_back(t);
          // Fill KFHit
          // TrajectoryStateOnSurface tsos = standalonePropagator_? lm.predictedState(): lm.updatedState();
          // layer = layerdisk->second->layer();
          // KFHit *kfhit = new KFHit(tsos, lm.recHit()->geographicalId(), tk, trackId, layer);
          // kfhits.push_back(*kfhit);
          break; // TODO: Currently only creates one TSOS per layer. Future versions should allow for multiple TSOS per layer with a cleaning step.
        }
      }
      if (!newcands.empty()){
        traj_kf.swap(newcands);
      } else {
        break;
      }
    }
    // Create TrackCandidates

    // Smooth Trajectories
    if (!traj_kf.empty()){
      Trajectory mytrajectory = traj_kf[0].toTrajectory();
      // if (trajectories.empty()) continue;

      /*
      edm::OwnVector<TrackingRecHit> hitsForTrackCandidate;
      for (auto r : trajectory.recHits()){
        hitsForTrackCandidate.push_back((r)->clone());
      };
      TrajectoryStateOnSurface initialTSOS = traj_kf[0].firstMeasurement().updatedState();
      TrajectorySeed seed = trajectory.seed();
      int seedIndex = 0;
      PTrajectoryStateOnDet PTSOD = trajectoryStateTransform::persistentState(initialTSOS, hitsForTrackCandidate.front().geographicalId().rawId());
      //signed char nLoops = t.nLoops();
      //auto stopReason = t.stopReason();
      //TrackCandidate tc(hitsForTrackCandidate, seed, PTSOD, edm::RefToBase<TrajectorySeed>(seed, seedIndex)); 
      //TrackCandidate tc(rh); 
      TrackCandidate tc(hitsForTrackCandidate, seed, PTSOD); 

      */
      
      // ------------
      // Build Tracks
      // ------------

      if (mytrajectory.isValid()!= true){
        std::cout << "Skipped building Tracks" << std::endl;
        continue;
      }

      // Smooth trajectory

      std::shared_ptr<const TrajectorySeed> pseed(new TrajectorySeed({}, {}, direction));
      mytrajectory.setSharedSeed(pseed);
      Trajectory trajectory;
      if (doSmoothing_){
        auto smoothed_trajectories = smoother_.trajectories(mytrajectory);
        if (!smoothed_trajectories.empty()){
          trajectory = smoothed_trajectories[0];
        } else {
          trajectory = mytrajectory;
        }
      } else {
        trajectory = mytrajectory;
      }


      auto meas = trajectory.measurements();
      for (auto it = meas.rbegin(); it != meas.rend(); ++it) {
      //for (auto& tm : trajectory.measurements()){
        TrajectoryStateOnSurface tsos = standalonePropagator_? it->predictedState(): it->updatedState();
        auto detid = it->recHit()->geographicalId();
        int layer;
        if (detid.rawId() == 0) continue;
        auto testgeom = static_cast<const HGCalGeometry*>(rhtools_.getSubdetectorGeometry(detid));
        if (testgeom->present(detid.rawId())){
          layer = rhtools_.getLayerWithOffset(detid.rawId());
        }
        else {
          layer = HGCDiskGeomDet::layerFromRawId(detid.rawId());
        }
        kfhits.emplace_back(tsos, it->recHit()->geographicalId(), tk, trackId, layer);
      }


      // degrees of freedom
      int ndof = 0;
      for (auto const& tm : trajectory.measurements()) {
        auto const& h = tm.recHitR();
        if (h.isValid()){
          ndof = ndof + float(h.dimension()) * h.weight();  // two virtual calls!
        }
      }
      ndof = ndof - 5;
      // Track Parameters
      auto chi2 = tk.chi2(); // needs updating
      auto charge = tk.charge();
      auto pos = tk.referencePoint(); // needs updating
      auto mom = tk.momentum();
      auto covariance = tk.covariance(); // needs updating
      auto algo = reco::TrackBase::undefAlgorithm;
      reco::Track out_Track = reco::Track(chi2, ndof, pos, mom, charge, covariance, algo);

      // Create TrackExtra
    
      TrajectoryStateOnSurface outertsos;
      TrajectoryStateOnSurface innertsos;
      unsigned int innerId, outerId;

      // ---  NOTA BENE: the convention is to sort hits and measurements "along the momentum".
      // This is consistent with innermost and outermost labels only for tracks from LHC collision
      if (!doBackwardPropagation_){
        if (mytrajectory.direction() == alongMomentum) {
          outertsos = mytrajectory.lastMeasurement().updatedState();
          innertsos = mytrajectory.firstMeasurement().updatedState();
          outerId = mytrajectory.lastMeasurement().recHit()->geographicalId().rawId();
          innerId = mytrajectory.firstMeasurement().recHit()->geographicalId().rawId();
        } else {
          outertsos = mytrajectory.firstMeasurement().updatedState();
          innertsos = mytrajectory.lastMeasurement().updatedState();
          outerId = mytrajectory.firstMeasurement().recHit()->geographicalId().rawId();
          innerId = mytrajectory.lastMeasurement().recHit()->geographicalId().rawId();
        }
      } else {
        if (mytrajectory.direction() == oppositeToMomentum) {
          outertsos = mytrajectory.lastMeasurement().updatedState();
          innertsos = mytrajectory.firstMeasurement().updatedState();
          outerId = mytrajectory.lastMeasurement().recHit()->geographicalId().rawId();
          innerId = mytrajectory.firstMeasurement().recHit()->geographicalId().rawId();
        } else {
          outertsos = mytrajectory.firstMeasurement().updatedState();
          innertsos = mytrajectory.lastMeasurement().updatedState();
          outerId = mytrajectory.firstMeasurement().recHit()->geographicalId().rawId();
          innerId = mytrajectory.lastMeasurement().recHit()->geographicalId().rawId();
        }
      }

      if (sources == nullptr) {
        // Seeds without a source track (GE0, outside-in): the source "track" is the seed state, so the
        // Track is built from the fit instead. Inner/outer by the distance from the IP, from the
        // smoothed trajectory when available (every state uses all the hits; the first state of the
        // filter has only the seed and one hit). Track parameters at the inner state, chi2 of the fit.
        const Trajectory& fitted = trajectory.isValid() ? trajectory : mytrajectory;
        const auto& mFirst = fitted.firstMeasurement();
        const auto& mLast = fitted.lastMeasurement();
        const bool firstIsInner = std::abs(mFirst.updatedState().globalPosition().z()) <
                                  std::abs(mLast.updatedState().globalPosition().z());
        const auto& mIn = firstIsInner ? mFirst : mLast;
        const auto& mOut = firstIsInner ? mLast : mFirst;
        innertsos = mIn.updatedState();
        outertsos = mOut.updatedState();
        innerId = mIn.recHit()->geographicalId().rawId();
        outerId = mOut.recHit()->geographicalId().rawId();
        const GlobalPoint x = innertsos.globalPosition();
        const GlobalVector p = innertsos.globalMomentum();
        out_Track = reco::Track(mytrajectory.chiSquared(), ndof, reco::TrackBase::Point(x.x(), x.y(), x.z()),
                                reco::TrackBase::Vector(p.x(), p.y(), p.z()), innertsos.charge(),
                                innertsos.curvilinearError().matrix(), algo);
      }

      GlobalPoint v = outertsos.globalParameters().position();
      GlobalVector p = outertsos.globalParameters().momentum();
      math::XYZVector outmom(p.x(), p.y(), p.z());
      math::XYZPoint outpos(v.x(), v.y(), v.z());
      v = innertsos.globalParameters().position();
      p = innertsos.globalParameters().momentum();
      math::XYZVector inmom(p.x(), p.y(), p.z());
      math::XYZPoint inpos(v.x(), v.y(), v.z());
      reco::TrackExtra out_trackExtras = reco::TrackExtra(outpos, outmom, true, inpos, inmom, true, outertsos.curvilinearError(), outerId, innertsos.curvilinearError(), innerId, trajectory.direction(), trajectory.seedRef());
      
      out_Track.setExtra(reco::TrackExtraRef(ref_trackextras, trackExtras.size()));
    
      reco::TrackExtra::TrajParams trajParams;
      reco::TrackExtra::Chi2sFive chi2s;
      Traj2TrackHits t2t;
      auto ih = selHits.size(); //selHits TrackingRecHitsCollection

      // --------------------------- Debugging 

      //auto const &meas = trajectory.measurements();
      if (!doBackwardPropagation_){
        if (trajectory.direction() == alongMomentum){
          for (auto& h : meas) selHits.push_back(h.recHit()->clone());
        } else {
          for (auto it = meas.rbegin(); it != meas.rend(); ++it) selHits.push_back(it->recHit()->clone());
        }
      } else {
        if (trajectory.direction() == oppositeToMomentum){
          for (auto& h : meas) selHits.push_back(h.recHit()->clone());
        } else {
          for (auto it = meas.rbegin(); it != meas.rend(); ++it) selHits.push_back(it->recHit()->clone());
        }
      }

      // -------------------------------------



      //t2t(trajectory, selHits, trajParams, chi2s);
      auto ie = selHits.size();
      out_trackExtras.setHits(rHits, ih, ie - ih); //rHits TrackingRecHitRefProd
      out_trackExtras.setTrajParams(std::move(trajParams), std::move(chi2s));
      //assert(out_trackExtras.trajParams().size() == out_trackExtras.recHitsSize());

      //for (; ih < ie; ++ih) {
      //  auto const& hit = (selHits)[ih];
      //  out_Track.appendHitPattern(hit, *ttopo);
      //}

      //out_trackExtras.setResiduals(trajectoryToResiduals(trajectory));

      trackExtras.push_back(out_trackExtras);
      tracks.push_back(out_Track);
      hgcSeedTrackIdx.push_back(trackId);
      /*


      // ----
      tx.setResiduals(trajectoryToResiduals(*theTraj));
      */ 
    }
    trackId++;
  }
}

template <typename TILES>
void HGCTrackingbyKalmanFilter<TILES>::dumpTiles(const TILES &tiles) const {
  edm::LogInfo("HGCTrackingbyKalmanFilter") << "Entered dumpTiles" << std::endl;
  constexpr int nEtaBin = TILES::constants_type_t::nEtaBins;
  constexpr int nPhiBin = TILES::constants_type_t::nPhiBins;
  edm::LogInfo("HGCTrackingbyKalmanFilter") << nEtaBin << "\t" <<nPhiBin << std::endl;
  auto lastLayerPerSide = static_cast<int>(rhtools_.lastLayer(false));
  edm::LogInfo("HGCTrackingbyKalmanFilter") << lastLayerPerSide << std::endl;
  int maxLayer = 2 * lastLayerPerSide - 1;
  for (int layer = 0; layer <= maxLayer; layer++) {
    for (int ieta = 0; ieta < nEtaBin; ieta++) {
      auto offset = ieta * nPhiBin;
      for (int phi = 0; phi < nPhiBin; phi++) {
        int iphi = ((phi % nPhiBin + nPhiBin) % nPhiBin);
        if (!tiles[layer][offset + iphi].empty()) {
          edm::LogInfo("HGCTrackingbyKalmanFilter") << "Layer: " << layer << " ieta: " << ieta << " phi: " << phi
                                                         << " " << tiles[layer][offset + iphi].size() << std::endl;
        }
      }
    }
  }
}

template <typename TILES>
void HGCTrackingbyKalmanFilter<TILES>::fillPSetDescription(edm::ParameterSetDescription &iDesc) {
  iDesc.add<int>("algo_verbosity", 0);
  iDesc.add<std::string>("propagator", "PropagatorWithMaterial"); 
  iDesc.add<std::string>("propagatorOpposite", "PropagatorWithMaterialOpposite");
  iDesc.add<std::string>("estimator", "Chi2");
  iDesc.add<edm::InputTag>("trajectorySeeds", edm::InputTag("hgcTrackSeedByGeneralTracks"));
  iDesc.add<edm::InputTag>("sourceTracks", edm::InputTag("hgcTrackSeedByGeneralTracks", "sourceTracks"));  // "" for seeds without a source track (ME0)
  iDesc.add<edm::InputTag>("HGCEEInput", edm::InputTag("HGCalRecHit", "HGCEERecHits"));
  iDesc.add<edm::InputTag>("HGCFHInput", edm::InputTag("HGCalRecHit", "HGCHEFRecHits"));
  iDesc.add<edm::InputTag>("HGCBHInput", edm::InputTag("HGCalRecHit", "HGCHEBRecHits"));
  iDesc.add<double>("rescaleFTSError",1);
  iDesc.add<double>("scaleWindow",1);
  iDesc.add<bool>("standalonePropagator",false); // If true, does not perform the update step of the Kalman Filter but only the propagation step
  iDesc.add<bool>("doBackwardPropagation",false); // If true, propagates the TSOS along the momentum direction. If false, propagates the TSOS opposite to the momentum direction
  iDesc.add<bool>("doSmoothing",false);
}

template class ticl::HGCTrackingbyKalmanFilter<TICLLayerTiles>;
//template class ticl::HGCTrackingbyKalmanFilter<TICLLayerTilesHFNose>;
