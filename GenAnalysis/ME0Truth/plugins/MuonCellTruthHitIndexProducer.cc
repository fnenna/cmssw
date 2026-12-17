// Truth hit index of the muon chambers keyed by cell, for the association of the DT, CSC and
// GEM segments (AllMuonSegmentToTruthBranchAssociatorsProducer on the merged collection of
// MuonSegmentMergerProducer).
//
// The generalisation of GEMStripTruthHitIndexProducer (which stays as it is, for the GEM-only
// association of the ME0Truth productions): a hit index with only the Muon channel, cell keyed,
// filled from the digi sim links, one hit per (DetId, cell, SimTrack):
//   GEM  simMuonGEMDigis:GEM                         (eta partition, strip), as before
//   DT   simMuonDTDigis                              (layer, wire)
//   CSC  simMuonCSCDigis:MuonCSCStripDigiSimLinks    (layer, strip)
// with the (EncodedEventId, trackId) key of the mixing, so pileup is included. The builder
// merges the repeated links of one (cell, SimTrack). The DetIds of the three subdetectors are
// distinct, so they share the channel. RPC is not filled (no RPC segment).
//
// Noise and background digis carry no link, so a rechit made of them has no truth and lowers
// the reco purity, as it should. An empty InputTag skips a subdetector.

#include <cstdint>
#include <limits>
#include <memory>

#include "DataFormats/Common/interface/DetSetVector.h"
#include "FWCore/Framework/interface/ConsumesCollector.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/InputTag.h"

#include "PhysicsTools/TruthInfo/interface/LogicalGraphHitIndexBuilder.h"
#include "SimDataFormats/DigiSimLinks/interface/DTDigiSimLinkCollection.h"
#include "SimDataFormats/GEMDigiSimLink/interface/GEMDigiSimLink.h"
#include "SimDataFormats/TrackerDigiSimLink/interface/StripDigiSimLink.h"
#include "SimDataFormats/TruthInfo/interface/Graph.h"
#include "SimDataFormats/TruthInfo/interface/LogicalGraphHitIndex.h"
#include "SimDataFormats/TruthInfo/interface/TruthGraph.h"

class MuonCellTruthHitIndexProducer : public edm::global::EDProducer<> {
public:
  explicit MuonCellTruthHitIndexProducer(edm::ParameterSet const& cfg);
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::StreamID, edm::Event&, edm::EventSetup const&) const override;

  // an empty InputTag means "skip this subdetector"
  template <typename T>
  static edm::EDGetTokenT<T> tokenOf(edm::ConsumesCollector&& cc, edm::InputTag const& tag) {
    return tag.label().empty() ? edm::EDGetTokenT<T>() : cc.template consumes<T>(tag);
  }

  const edm::EDGetTokenT<truth::Graph> graphToken_;
  const edm::EDGetTokenT<TruthGraph> rawGraphToken_;
  const edm::EDGetTokenT<edm::DetSetVector<GEMDigiSimLink>> gemLinksToken_;
  const edm::EDGetTokenT<DTDigiSimLinkCollection> dtLinksToken_;
  const edm::EDGetTokenT<edm::DetSetVector<StripDigiSimLink>> cscLinksToken_;
  const bool gemInTimeOnly_;
  const bool sharedSubgraphStore_;
};

MuonCellTruthHitIndexProducer::MuonCellTruthHitIndexProducer(edm::ParameterSet const& cfg)
    : graphToken_(consumes<truth::Graph>(cfg.getParameter<edm::InputTag>("src"))),
      rawGraphToken_(consumes<TruthGraph>(cfg.getParameter<edm::InputTag>("rawSrc"))),
      gemLinksToken_(tokenOf<edm::DetSetVector<GEMDigiSimLink>>(consumesCollector(),
                                                                cfg.getParameter<edm::InputTag>("gemDigiSimLinks"))),
      dtLinksToken_(
          tokenOf<DTDigiSimLinkCollection>(consumesCollector(), cfg.getParameter<edm::InputTag>("dtDigiSimLinks"))),
      cscLinksToken_(tokenOf<edm::DetSetVector<StripDigiSimLink>>(
          consumesCollector(), cfg.getParameter<edm::InputTag>("cscStripDigiSimLinks"))),
      gemInTimeOnly_(cfg.getParameter<bool>("gemInTimeOnly")),
      sharedSubgraphStore_(cfg.getParameter<bool>("sharedSubgraphStore")) {
  produces<truth::LogicalGraphHitIndex>();
}

void MuonCellTruthHitIndexProducer::produce(edm::StreamID, edm::Event& event, edm::EventSetup const&) const {
  auto const& graph = event.get(graphToken_);
  auto const& rawGraph = event.get(rawGraphToken_);

  truth::LogicalGraphHitIndexBuilder builder(graph.nParticles(), sharedSubgraphStore_);

  // particle <-> SimTrack, and the parent -> child links of the subgraphs: as in
  // TruthLogicalGraphHitIndexProducer::fillTrackToParticleMap (and GEMStripTruthHitIndexProducer)
  for (uint32_t particleId = 0; particleId < graph.nParticles(); ++particleId) {
    auto const& particle = graph.particles()[particleId];
    if (!particle.hasSim() || particle.simNode < 0)
      continue;
    const auto simNode = static_cast<uint32_t>(particle.simNode);
    if (simNode >= rawGraph.nNodes())
      continue;
    auto const& ref = rawGraph.nodeRef(simNode);
    if (ref.kind() != TruthGraph::NodeKind::SimTrack)
      continue;
    const int64_t key = ref.key();
    if (key <= 0 || key > static_cast<int64_t>(std::numeric_limits<uint32_t>::max()))
      continue;
    builder.setSimTrackForParticle(particleId, rawGraph.nodeEventId(simNode), static_cast<uint32_t>(key));
  }
  for (uint32_t parentId = 0; parentId < graph.nParticles(); ++parentId) {
    for (const uint32_t vertexId : graph.decayVertices(parentId)) {
      if (vertexId >= graph.nVertices())
        continue;
      for (const uint32_t childId : graph.outgoingParticles(vertexId))
        builder.addParticleChild(parentId, childId);
    }
  }

  builder.setCellKeyed(truth::HitChannel::Muon, true);

  // GEM: (eta partition, strip), exactly as GEMStripTruthHitIndexProducer
  if (!gemLinksToken_.isUninitialized()) {
    auto const links = event.getHandle(gemLinksToken_);
    if (links.isValid()) {
      for (auto const& detSet : *links)
        for (auto const& link : detSet) {
          if (gemInTimeOnly_ && link.getBx() != 0)
            continue;
          builder.addHit(truth::HitChannel::Muon,
                         link.getEventId().rawId(),
                         link.getTrackId(),
                         detSet.detId(),
                         1.f,
                         static_cast<uint32_t>(link.getStrip()));
        }
    } else {
      edm::LogWarning("MuonCellTruthHitIndexProducer") << "GEM digi sim links not found: no GEM truth";
    }
  }

  // DT: (layer, wire)
  if (!dtLinksToken_.isUninitialized()) {
    auto const links = event.getHandle(dtLinksToken_);
    if (links.isValid()) {
      for (auto layer = links->begin(); layer != links->end(); ++layer) {
        const uint32_t detId = (*layer).first.rawId();
        for (auto link = (*layer).second.first; link != (*layer).second.second; ++link)
          builder.addHit(truth::HitChannel::Muon,
                         link->eventId().rawId(),
                         link->SimTrackId(),
                         detId,
                         1.f,
                         static_cast<uint32_t>(link->wire()));
      }
    } else {
      edm::LogWarning("MuonCellTruthHitIndexProducer") << "DT digi sim links not found: no DT truth";
    }
  }

  // CSC: (layer, strip)
  if (!cscLinksToken_.isUninitialized()) {
    auto const links = event.getHandle(cscLinksToken_);
    if (links.isValid()) {
      for (auto const& detSet : *links)
        for (auto const& link : detSet)
          builder.addHit(truth::HitChannel::Muon,
                         link.eventId().rawId(),
                         link.SimTrackId(),
                         detSet.detId(),
                         1.f,
                         static_cast<uint32_t>(link.channel()));
    } else {
      edm::LogWarning("MuonCellTruthHitIndexProducer") << "CSC strip digi sim links not found: no CSC truth";
    }
  }

  event.put(std::make_unique<truth::LogicalGraphHitIndex>(builder.finish()));
}

void MuonCellTruthHitIndexProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("src", edm::InputTag("truthLogicalGraphProducer"));
  desc.add<edm::InputTag>("rawSrc", edm::InputTag("mix"))
      ->setComment("Raw TruthGraph of the mixing (signal + pileup), for the particle <-> SimTrack map");
  desc.add<edm::InputTag>("gemDigiSimLinks", edm::InputTag("simMuonGEMDigis", "GEM"));
  desc.add<edm::InputTag>("dtDigiSimLinks", edm::InputTag("simMuonDTDigis"));
  desc.add<edm::InputTag>("cscStripDigiSimLinks", edm::InputTag("simMuonCSCDigis", "MuonCSCStripDigiSimLinks"));
  desc.add<bool>("gemInTimeOnly", false)
      ->setComment("Keep only the GEM links of BX 0. Off: an out-of-time particle is not in the graph anyway");
  desc.add<bool>("sharedSubgraphStore", true);
  descriptions.add("muonCellTruthHitIndexProducer", desc);
}

DEFINE_FWK_MODULE(MuonCellTruthHitIndexProducer);
