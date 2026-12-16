#include "ME0MuonIDFeatures.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

#include "DataFormats/GEMRecHit/interface/GEMSegment.h"
#include "DataFormats/GeometrySurface/interface/Plane.h"
#include "DataFormats/GeometrySurface/interface/TrapezoidalPlaneBounds.h"
#include "DataFormats/Math/interface/deltaPhi.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/MuonDetId/interface/GEMDetId.h"
#include "DataFormats/MuonDetId/interface/MuonSubdetId.h"
#include "Geometry/GEMGeometry/interface/GEMGeometry.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "TrackingTools/GeomPropagators/interface/Propagator.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateOnSurface.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateTransform.h"

namespace ticl::me0id {

  const std::array<const char *, kNFeatures> kFeatureNames = {
      "abs_dx_pull",       "abs_ddxdz_pull",     "abs_ddphidz",        "abs_dy",            "abs_ddydz",
      "me0_chi2_ndof",     "me0_n_hits",         "me0_edge_x",         "me0_edge_y",        "tk_chi2_ndof",
      "tk_n_lost_hits",    "ts_e_over_p",        "ts_prob_muon",       "ts_layer_e_rms_rel", "ts_sigma_pca2",
      "ts_angle_pca_track", "ts_dR_axis_me0",    "ts_dR_last_lc_me0",  "kf_me0_dx_pull",    "kf_me0_ddxdz_pull",
      "kf_me0_dy_local",   "kf_me0_ddydz_local", "kf_me0_rdphi_pull",  "kf_me0_dR",         "kf_me0_dangle"};

  namespace {
    // index of each variable in the model input
    enum Index : unsigned {
      kMe0DxPull = 0,
      kMe0DdxdzPull,
      kMe0Ddphidz,
      kMe0DyLocal,
      kMe0DdydzLocal,
      kMe0Chi2Ndof,
      kMe0NHits,
      kMe0EdgeX,
      kMe0EdgeY,
      kTkChi2Ndof,
      kTkNLostHits,
      kTsEOverP,
      kTsProbMuon,
      kTsLayerERmsRel,
      kTsSigmaPca2,
      kTsAnglePcaTrack,
      kTsDRAxisMe0,
      kTsDRLastLcMe0,
      kKfDxPull,
      kKfDdxdzPull,
      kKfDyLocal,
      kKfDdydzLocal,
      kKfRdphiPull,
      kKfDR,
      kKfDangle
    };
    // pre-processing of the training (me0_bdt_final.py): |x| and "negative -> NaN" variables
    constexpr std::array<bool, kNFeatures> kAbs = {true,  true,  true,  true,  true,  false, false, false, false,
                                                   false, false, false, false, false, false, false, false, false,
                                                   true,  true,  true,  true,  true,  false, false};
    constexpr std::array<bool, kNFeatures> kNegNaN = {false, false, false, false, false, true,  false, false, false,
                                                      true,  true,  true,  false, true,  true,  true,  true,  true,
                                                      false, false, false, false, false, false, false};
    constexpr float kNaN = std::numeric_limits<float>::quiet_NaN();

    // angle between two 3-vectors, -1 if either is null (as the ntuplizer)
    float angle(double ax, double ay, double az, double bx, double by, double bz) {
      const double na = std::sqrt(ax * ax + ay * ay + az * az);
      const double nb = std::sqrt(bx * bx + by * by + bz * bz);
      if (na <= 0. || nb <= 0.)
        return -1.f;
      const double c = std::clamp((ax * bx + ay * by + az * bz) / (na * nb), -1., 1.);
      return static_cast<float>(std::acos(c));
    }

    // The ME0 chamber match and segment of the me0_* variables
    struct ME0Match {
      bool ok = false;
      DetId chamberId;
      const GEMSegment *seg = nullptr;
      float segDphidz = -999.f;
    };
    struct Point {
      bool ok = false;
      GlobalPoint pos;
    };
    struct Segment {
      bool ok = false;
      GlobalPoint pos;
      GlobalVector dir;
    };
  }  // namespace

  bool hasME0Match(const reco::Muon &muon) {
    for (const auto &cm : muon.matches())
      if (cm.detector() == MuonSubdetId::GEM && cm.station() == 0)
        return true;
    return false;
  }

  int kfNValidHits(const reco::Track &kf) {
    if (!kf.extra().isAvailable() || !kf.extra()->recHitsOk())
      return -1;
    int n = 0;
    for (auto it = kf.recHitsBegin(); it != kf.recHitsEnd(); ++it)
      n += (*it)->isValid() ? 1 : 0;
    return n;
  }

  Result compute(const Inputs &in) {
    Result res;
    auto &x = res.raw;
    const reco::Track &tk = in.track;

    // ── defaults of the ntuplizer (clearBranches) ──
    x.fill(-999.f);
    x[kMe0Chi2Ndof] = -1.f;
    x[kMe0NHits] = -1.f;

    // ── tracker track ──
    x[kTkChi2Ndof] = (tk.ndof() > 0) ? static_cast<float>(tk.normalizedChi2()) : -1.f;
    x[kTkNLostHits] = tk.hitPattern().numberOfLostHits(reco::HitPattern::MISSING_OUTER_HITS);

    // ── ME0 segment variables: the first GEM station-0 chamber match with a segment ──
    ME0Match match;
    Point firstHit;
    Segment segment;
    float me0DxLocal = -999.f, dphidzTrack = -999.f, dphidzSeg = -999.f;
    bool segmentFound = false;
    for (const auto &cm : in.muon.matches()) {
      if (cm.detector() != MuonSubdetId::GEM || cm.station() != 0)
        continue;
      res.hasME0Match = true;
      if (segmentFound)
        continue;
      for (const auto &sm : cm.gemMatches) {
        if (sm.gemSegmentRef.isNull())
          continue;
        const GEMSegment &seg = *sm.gemSegmentRef;
        const LocalPoint segLPos = seg.localPosition();
        match = {true, cm.id, &seg, std::abs(sm.dPhidZ) < 9000.f ? sm.dPhidZ : -999.f};
        me0DxLocal = cm.x - segLPos.x();
        x[kMe0DyLocal] = cm.y - segLPos.y();
        x[kMe0EdgeX] = cm.edgeX;
        x[kMe0EdgeY] = cm.edgeY;
        const int ndof = seg.degreesOfFreedom();
        const int nHitsRaw = seg.nRecHits();
        x[kMe0NHits] = (nHitsRaw > 0) ? nHitsRaw : (ndof > 0 ? (ndof + 4) / 2 : -1);
        x[kMe0Chi2Ndof] = (ndof > 0) ? static_cast<float>(seg.chi2() / ndof) : -1.f;
        const LocalVector segDir = seg.localDirection();
        if (segDir.z() != 0.f) {
          const float ddxdz = cm.dXdZ - segDir.x() / segDir.z();
          x[kMe0DdydzLocal] = cm.dYdZ - segDir.y() / segDir.z();
          const float sDxdz2 = cm.dXdZErr * cm.dXdZErr + seg.localDirectionError().xx();
          if (sDxdz2 > 0.f)
            x[kMe0DdxdzPull] = ddxdz / std::sqrt(sDxdz2);
        }
        const float sX2 = cm.xErr * cm.xErr + seg.localPositionError().xx();
        if (sX2 > 0.f)
          x[kMe0DxPull] = me0DxLocal / std::sqrt(sX2);
        if (std::abs(cm.dPhidZ) < 9000.f)
          dphidzTrack = cm.dPhidZ;
        if (std::abs(sm.dPhidZ) < 9000.f)
          dphidzSeg = sm.dPhidZ;
        if (dphidzTrack > -998.f && dphidzSeg > -998.f)
          x[kMe0Ddphidz] = dphidzTrack - dphidzSeg;
        // first rechit of the segment: the one closest to the IP (min |z|)
        for (const auto &rh : seg.specificRecHits()) {
          const GEMEtaPartition *roll = in.gemGeom.etaPartition(rh.gemId());
          if (roll == nullptr)
            continue;
          const GlobalPoint gp = roll->toGlobal(rh.localPosition());
          if (!firstHit.ok || std::abs(gp.z()) < std::abs(firstHit.pos.z()))
            firstHit = {true, gp};
        }
        // the segment in global coordinates, direction pointing away from the IP
        if (const GeomDet *segDet = in.gemGeom.idToDet(seg.geographicalId())) {
          GlobalVector dir = segDet->toGlobal(seg.localDirection());
          const GlobalPoint pos = segDet->toGlobal(seg.localPosition());
          if (dir.z() * pos.z() < 0.f)
            dir = -dir;
          if (dir.mag() > 0.f && std::abs(dir.z()) > 1e-6f)
            segment = {true, pos, dir.unit()};
        }
        segmentFound = true;
        break;
      }
      // geometric fallback only if no chamber has provided a segment yet
      if (!segmentFound && me0DxLocal == -999.f) {
        me0DxLocal = cm.x;
        x[kMe0DyLocal] = cm.y;
        x[kMe0EdgeX] = cm.edgeX;
        x[kMe0EdgeY] = cm.edgeY;
        x[kMe0NHits] = -1.f;
      }
    }

    // ── first trackster in the cone around the track outer momentum (same endcap) ──
    const auto coneDir = tk.outerOk() ? tk.outerMomentum() : tk.momentum();
    const float coneEta = coneDir.eta(), conePhi = coneDir.phi();
    const Trackster *ts = nullptr;
    float bestDr = 0.f;
    for (unsigned i = 0; i < in.tracksters.size(); ++i) {
      const auto &t = in.tracksters[i];
      const auto &bary = t.barycenter();
      if (bary.eta() * coneEta < 0)
        continue;
      const float dr = reco::deltaR(bary.eta(), bary.phi(), coneEta, conePhi);
      if (dr >= static_cast<float>(in.coneDR))
        continue;
      if (ts == nullptr || dr < bestDr) {
        ts = &t;
        bestDr = dr;
      }
    }
    if (ts == nullptr) {
      // no trackster in the cone: the trackster variables are missing
      for (unsigned i = kTsEOverP; i <= kTsDRLastLcMe0; ++i)
        x[i] = kNaN;
    } else {
      const auto &bary = ts->barycenter();
      const float tkP = static_cast<float>(tk.p());
      x[kTsEOverP] = tkP > 0.f ? ts->raw_energy() / tkP : -1.f;
      x[kTsProbMuon] = ts->id_probability(Trackster::ParticleType::muon);
      x[kTsSigmaPca2] = ts->sigmasPCA()[1];
      const auto &axis = ts->eigenvectors(0);
      const bool hasAxis = axis.mag2() > 0.f;
      x[kTsAnglePcaTrack] = angle(axis.x(), axis.y(), axis.z(), tk.px(), tk.py(), tk.pz());

      // per-layer energy and the layer cluster with the largest |z|
      std::map<int, float> layerE;
      float eTot = 0.f;
      bool haveLastLc = false;
      math::XYZPoint lastLc;
      for (unsigned lcIdx : ts->vertices()) {
        if (lcIdx >= in.layerClusters.size())
          continue;
        const auto &lc = in.layerClusters[lcIdx];
        if (lc.hitsAndFractions().empty())
          continue;
        const int layer = static_cast<int>(in.rhtools.getLayerWithOffset(lc.hitsAndFractions()[0].first));
        const float e = static_cast<float>(lc.energy());
        layerE[layer] += e;
        eTot += e;
        const auto &pos = lc.position();
        if (!haveLastLc || std::abs(pos.z()) > std::abs(lastLc.z())) {
          haveLastLc = true;
          lastLc = pos;
        }
      }
      float layerERmsRel = 0.f;
      if (!layerE.empty()) {
        const int nLayers = static_cast<int>(layerE.size());
        const float layerEMean = eTot / nLayers;
        float var = 0.f;
        for (const auto &kv : layerE)
          var += (kv.second - layerEMean) * (kv.second - layerEMean);
        layerERmsRel = layerEMean > 0.f ? std::sqrt(var / nLayers) / layerEMean : 0.f;
      }
      x[kTsLayerERmsRel] = layerERmsRel;

      // last layer cluster -> first rechit of the ME0 segment
      x[kTsDRLastLcMe0] = -1.f;
      if (haveLastLc && firstHit.ok)
        x[kTsDRLastLcMe0] = reco::deltaR(lastLc.eta(), lastLc.phi(), firstHit.pos.eta(), firstHit.pos.phi());

      // trackster PCA axis through the barycenter, extrapolated to the first ME0 rechit
      x[kTsDRAxisMe0] = -1.f;
      if (firstHit.ok && hasAxis && std::abs(axis.z()) >= 1e-6f) {
        const auto &h = firstHit.pos;
        const float t = (h.z() - bary.z()) / axis.z();
        const Trackster::Vector q(bary.x() + t * axis.x(), bary.y() + t * axis.y(), h.z());
        x[kTsDRAxisMe0] = reco::deltaR(q.eta(), q.phi(), h.eta(), h.phi());
      }
    }

    // ── HGCAL KF track vs ME0 segment ──
    if (in.kfTrack != nullptr) {
      res.kfNValidHits = kfNValidHits(*in.kfTrack);
      if (in.kfTrack->extra().isAvailable() && (segment.ok || match.ok)) {
        const FreeTrajectoryState fts = trajectoryStateTransform::outerFreeState(*in.kfTrack, &in.bField);
        // on the surface of the chamber of the match
        if (match.ok) {
          const GeomDet *chamber = in.gemGeom.idToDet(match.chamberId);
          const TrajectoryStateOnSurface tsos =
              chamber ? in.propagator.propagate(fts, chamber->surface()) : TrajectoryStateOnSurface();
          if (tsos.isValid()) {
            const GEMSegment &seg = *match.seg;
            const LocalPoint lPos = tsos.localPosition();
            const LocalVector lDir = tsos.localDirection();
            const float dxLocal = lPos.x() - seg.localPosition().x();
            x[kKfDyLocal] = lPos.y() - seg.localPosition().y();
            float ddxdz = -999.f;
            if (lDir.z() != 0.f) {
              const LocalVector segDir = seg.localDirection();
              if (segDir.z() != 0.f) {
                ddxdz = lDir.x() / lDir.z() - segDir.x() / segDir.z();
                x[kKfDdydzLocal] = lDir.y() / lDir.z() - segDir.y() / segDir.z();
              }
            }
            if (tsos.hasError()) {
              const float sX2 = tsos.localError().positionError().xx() + seg.localPositionError().xx();
              if (sX2 > 0.f)
                x[kKfDxPull] = dxLocal / std::sqrt(sX2);
              const AlgebraicSymMatrix55 cov = tsos.localError().matrix();
              const float sDxdz2 = cov(1, 1) + seg.localDirectionError().xx();
              if (sDxdz2 > 0.f && ddxdz > -998.f)
                x[kKfDdxdzPull] = ddxdz / std::sqrt(sDxdz2);
            }
          }
        }
        // propagated with material to the plane z = z(segment)
        if (segment.ok) {
          const GlobalPoint &segPos = segment.pos;
          const float segEta = segPos.eta(), segPhi = segPos.phi();
          const auto plane = Plane::build(Plane::PositionType(0, 0, segPos.z()), Plane::RotationType());
          const TrajectoryStateOnSurface tsos = in.propagator.propagate(fts, *plane);
          if (tsos.isValid()) {
            const GlobalPoint p = tsos.globalPosition();
            const float rSeg = segPos.perp(), rProp = p.perp();
            const float dphi = reco::deltaPhi(segPhi, static_cast<float>(p.phi()));
            const float rdphi = rSeg * dphi;
            x[kKfDR] = reco::deltaR(segEta, segPhi, static_cast<float>(p.eta()), static_cast<float>(p.phi()));
            if (tsos.hasError() && rProp > 0.f) {
              const auto err = tsos.cartesianError().position();
              const float ux = -p.y() / rProp, uy = p.x() / rProp;
              const float var = ux * ux * err.cxx() + 2.f * ux * uy * err.cyx() + uy * uy * err.cyy();
              if (var > 0.f)
                x[kKfRdphiPull] = rdphi / std::sqrt(var);
            }
            const GlobalVector mom = tsos.globalMomentum();
            if (mom.mag() > 0.f) {
              const float c = std::clamp(static_cast<float>(mom.unit().dot(segment.dir)), -1.f, 1.f);
              x[kKfDangle] = std::acos(c);
            }
          }
        }
      }
    }

    // ── pre-processing of the training ──
    for (unsigned i = 0; i < kNFeatures; ++i) {
      float v = x[i];
      if (v < -900.f)
        v = kNaN;
      if (kNegNaN[i] && v < 0.f)
        v = kNaN;
      if (kAbs[i])
        v = std::abs(v);
      if (!std::isfinite(v))
        v = kNaN;
      res.features[i] = v;
    }
    return res;
  }

}  // namespace ticl::me0id
