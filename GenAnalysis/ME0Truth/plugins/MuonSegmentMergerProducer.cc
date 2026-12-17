// Every muon segment of the event in one collection: clones of the DT 4D segments, of the CSC
// segments and of the GEM segments (GE0 / ME0, GE1/1, GE2/1), in this order, as an
// edm::OwnVector<TrackingRecHit>. The subdetector and the station of a segment are in its
// DetId (MuonSubdetId::DT / CSC / GEM; DTChamberId, CSCDetId, GEMDetId).
//
// The segment of index k of an input collection is at offsets[i] + k of the merged one, i = 0
// (DT), 1 (CSC), 2 (GEM): k is the key of the edm::Ref the muons hold (MuonSegmentMatch
// dtSegmentRef / cscSegmentRef / gemSegmentRef), since a RangeMap is iterated in key order.
// "offsets" has 4 entries, the last one being the size of the merged collection. A missing
// input (or an empty InputTag) adds no segment.
//
// The merged collection is the input of AllMuonSegmentToTruthBranchAssociatorsProducer.

#include <memory>
#include <vector>

#include "DataFormats/CSCRecHit/interface/CSCSegmentCollection.h"
#include "DataFormats/DTRecHit/interface/DTRecSegment4DCollection.h"
#include "DataFormats/GEMRecHit/interface/GEMSegmentCollection.h"
#include "DataFormats/TrackingRecHit/interface/TrackingRecHitFwd.h"
#include "FWCore/Framework/interface/ConsumesCollector.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/InputTag.h"

class MuonSegmentMergerProducer : public edm::global::EDProducer<> {
public:
  explicit MuonSegmentMergerProducer(edm::ParameterSet const& cfg);
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::StreamID, edm::Event&, edm::EventSetup const&) const override;

  // an empty InputTag means "no segment of this subdetector"
  template <typename T>
  static edm::EDGetTokenT<T> tokenOf(edm::ConsumesCollector&& cc, edm::InputTag const& tag) {
    return tag.label().empty() ? edm::EDGetTokenT<T>() : cc.template consumes<T>(tag);
  }

  const edm::EDGetTokenT<DTRecSegment4DCollection> dtToken_;
  const edm::EDGetTokenT<CSCSegmentCollection> cscToken_;
  const edm::EDGetTokenT<GEMSegmentCollection> gemToken_;
};

MuonSegmentMergerProducer::MuonSegmentMergerProducer(edm::ParameterSet const& cfg)
    : dtToken_(tokenOf<DTRecSegment4DCollection>(consumesCollector(), cfg.getParameter<edm::InputTag>("dtSegments"))),
      cscToken_(tokenOf<CSCSegmentCollection>(consumesCollector(), cfg.getParameter<edm::InputTag>("cscSegments"))),
      gemToken_(tokenOf<GEMSegmentCollection>(consumesCollector(), cfg.getParameter<edm::InputTag>("gemSegments"))) {
  produces<TrackingRecHitCollection>();
  produces<std::vector<unsigned int>>("offsets");
}

void MuonSegmentMergerProducer::produce(edm::StreamID, edm::Event& event, edm::EventSetup const&) const {
  auto merged = std::make_unique<TrackingRecHitCollection>();
  auto offsets = std::make_unique<std::vector<unsigned int>>();
  offsets->push_back(0);

  auto append = [&](auto const& token) {
    if (!token.isUninitialized()) {
      auto const segments = event.getHandle(token);
      if (segments.isValid())
        for (auto const& segment : *segments)
          merged->push_back(segment.clone());
    }
    offsets->push_back(merged->size());
  };
  append(dtToken_);
  append(cscToken_);
  append(gemToken_);

  event.put(std::move(merged));
  event.put(std::move(offsets), "offsets");
}

void MuonSegmentMergerProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("dtSegments", edm::InputTag("dt4DSegments"));
  desc.add<edm::InputTag>("cscSegments", edm::InputTag("cscSegments"));
  desc.add<edm::InputTag>("gemSegments", edm::InputTag("gemSegments"));
  descriptions.add("muonSegmentMerger", desc);
}

DEFINE_FWK_MODULE(MuonSegmentMergerProducer);
