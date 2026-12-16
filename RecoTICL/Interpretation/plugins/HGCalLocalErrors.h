#ifndef RecoTICL_Interpretation_HGCalLocalErrors_h
#define RecoTICL_Interpretation_HGCalLocalErrors_h

// Local position errors of the HGCAL cells used as Kalman Filter measurements.
//
// Same computation as the HGCalGeometry::getLocalError() of the Kalman Filter branch, kept here
// so that HGCalGeometry (and RecHitTools) are not modified: adding data members to HGCalGeometry
// changes its layout and would require recompiling every package that depends on it.
//  - silicon (HGCAL and HFNose) hexagonal cells: the covariance of a uniform hexagon of the cell
//    area, cached per geometry and wafer type from the first valid cell of that type (as
//    HGCalGeometry::fillLocalErrorCache() did), computed per cell for a type with no cached value;
//  - scintillator tiles: the covariance of a uniform rectangle of the tile size in r and r*phi,
//    rotated to the tile phi; computed per cell (the original cached it for every tile at the
//    geometry load: same values, without a per-stream copy of the cache).

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

#include "DataFormats/DetId/interface/DetId.h"
#include "DataFormats/ForwardDetId/interface/ForwardSubdetector.h"
#include "DataFormats/ForwardDetId/interface/HFNoseDetId.h"
#include "DataFormats/ForwardDetId/interface/HGCSiliconDetId.h"
#include "DataFormats/GeometrySurface/interface/LocalError.h"
#include "Geometry/CaloGeometry/interface/CaloGeometry.h"
#include "Geometry/HGCalGeometry/interface/HGCalGeometry.h"

namespace ticl {

  class HGCalLocalErrors {
  public:
    // To call when the CaloGeometry changes (same place as RecHitTools::setGeometry).
    void setGeometry(const CaloGeometry& geom) {
      geom_ = &geom;
      caches_.clear();
      for (auto det : {DetId::HGCalEE, DetId::HGCalHSi, DetId::HGCalHSc})
        fillCache(geom.getSubdetectorGeometry(det, ForwardSubdetector::ForwardEmpty));
      fillCache(geom.getSubdetectorGeometry(DetId::Forward, ForwardSubdetector::HFNose));
    }

    LocalError localError(const DetId& id) const {
      const HGCalGeometry* hg = subdetectorGeometry(id);
      if (hg->topology().tileTrapezoid())
        return scintillatorError(*hg, id);
      const auto it = caches_.find(hg);
      const Cache* cache = (it != caches_.end()) ? &it->second : nullptr;
      float var;
      if (hg->topology().isHFNose()) {
        const bool fine = HFNoseDetId(id).type() == HFNoseDetId::HFNoseFine;
        const bool init = cache && (fine ? cache->isInitFine : cache->isInitCoarse);
        var = init ? (fine ? cache->fineError : cache->coarseError) : hexError(*hg, id);
      } else {
        const bool fine = HGCSiliconDetId(id).type() == HGCSiliconDetId::HGCalHD120;
        const bool init = cache && (fine ? cache->isInitFine : cache->isInitCoarse);
        var = init ? (fine ? cache->fineError : cache->coarseError) : hexError(*hg, id);
      }
      return LocalError(var, 0, var);
    }

  private:
    // Errors of the silicon cells of one HGCalGeometry, per wafer type
    struct Cache {
      float fineError = 0.f, coarseError = 0.f;
      bool isInitFine = false, isInitCoarse = false;
    };

    const HGCalGeometry* subdetectorGeometry(const DetId& id) const {
      // as RecHitTools::getSubdetectorGeometry
      const DetId::Detector det = id.det();
      const int subdet = (det == DetId::HGCalEE || det == DetId::HGCalHSi || det == DetId::HGCalHSc)
                             ? ForwardSubdetector::ForwardEmpty
                             : id.subdetId();
      return static_cast<const HGCalGeometry*>(geom_->getSubdetectorGeometry(det, subdet));
    }

    void fillCache(const CaloSubdetectorGeometry* subGeom) {
      const HGCalGeometry* hg = dynamic_cast<const HGCalGeometry*>(subGeom);
      if (hg == nullptr || hg->topology().tileTrapezoid())
        return;
      Cache& cache = caches_[hg];
      const bool nose = hg->topology().isHFNose();
      for (auto const& id : hg->getValidDetIds()) {
        const bool fine = nose ? HFNoseDetId(id).type() == HFNoseDetId::HFNoseFine
                               : HGCSiliconDetId(id).type() == HGCSiliconDetId::HGCalHD120;
        bool& isInit = fine ? cache.isInitFine : cache.isInitCoarse;
        if (isInit)
          continue;
        (fine ? cache.fineError : cache.coarseError) = hexError(*hg, id);
        isInit = true;
        if (cache.isInitFine && cache.isInitCoarse)
          break;
      }
    }

    static float hexError(const HGCalGeometry& hg, const DetId& id) {
      // Error equals the covariance matrix of a hexagonal area
      float A = hg.getArea(id);
      float a = sqrt(2 * A / (3 * sqrt(3)));  // side length of the hexagon
      float var = pow(a, 4) * 5 * sqrt(3) / (16 * A);
      return var;
    }

    template <typename T>
    static T squareVar(T b, T h) {
      return b * pow(h, 3) / 12;
    }

    static LocalError scintillatorError(const HGCalGeometry& hg, const DetId& id) {
      const GlobalPoint& pos = hg.getPosition(id);
      float r = sqrt(pos.x() * pos.x() + pos.y() * pos.y());
      auto layer = hg.topology().dddConstants().getLayer(pos.z(), true);
      const auto& radiusLayer = hg.topology().dddConstants().getRadiusLayer(layer);
      int idx = static_cast<int>(std::lower_bound(radiusLayer.begin(), radiusLayer.end(), r) - radiusLayer.begin());
      float rmax = radiusLayer[idx];
      float rmin = radiusLayer[idx - 1];
      float phi = atan2(pos.y(), pos.x());
      float dphi = hg.getGeometry(id)->phiSpan();

      float h = rmax - rmin;
      float b = (rmax + rmin) * sin(dphi / 2);
      float A = b * h;

      LocalError lerr(squareVar(b, h) / A, 0, squareVar(h, b) / A);
      lerr = lerr.rotate(phi - M_PI / 2);
      return lerr;
    }

    const CaloGeometry* geom_ = nullptr;
    std::unordered_map<const HGCalGeometry*, Cache> caches_;
  };

}  // namespace ticl

#endif
