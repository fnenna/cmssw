// Truth hit index of the GEM strips (GE0 / ME0, GE1/1, GE2/1), keyed by (eta partition, strip).
//
// The standard TruthLogicalGraphHitIndexProducer fills the Muon channel from the PSimHits and
// keys it by DetId alone: for GEM the DetId is a whole eta partition, so a reco rechit is
// "shared" with every particle that crossed the same eta partition, wherever it crossed it.
// At PU200 that makes the GEM-segment association almost meaningless.
//
// This producer builds a second hit index with only the Muon channel, filled from the digi
// sim links of the GEM digitizer (simMuonGEMDigis:GEM): one hit per (eta partition, strip,
// SimTrack) that fired the strip, with the same (EncodedEventId, trackId) key the mixing
// uses, so pileup is included. The channel is cell keyed, the cell being the strip, as the
// Tracker channel is keyed by its digi channel. The GEM-segment associator is pointed at it
// (its recoHits adapter already emits the strips of each rechit cluster, widened by one).
//
// Noise and background digis carry no link, so a rechit made of them has no truth and lowers
// the reco purity, as it should. The graph (truthLogicalGraphProducer) and the raw graph
// (mix) are read from the input: the particle <-> SimTrack map is built as in the standard
// producer.

#include <cstdint>
#include <limits>
#include <memory>

#include "DataFormats/Common/interface/DetSetVector.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/InputTag.h"

#include "PhysicsTools/TruthInfo/interface/LogicalGraphHitIndexBuilder.h"
#include "SimDataFormats/GEMDigiSimLink/interface/GEMDigiSimLink.h"
#include "SimDataFormats/TruthInfo/interface/Graph.h"
#include "SimDataFormats/TruthInfo/interface/LogicalGraphHitIndex.h"
#include "SimDataFormats/TruthInfo/interface/TruthGraph.h"

class GEMStripTruthHitIndexProducer : public edm::global::EDProducer<> {
public:
  explicit GEMStripTruthHitIndexProducer(edm::ParameterSet const& cfg);
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::StreamID, edm::Event&, edm::EventSetup const&) const override;

  const edm::EDGetTokenT<truth::Graph> graphToken_;
  const edm::EDGetTokenT<TruthGraph> rawGraphToken_;
  const edm::EDGetTokenT<edm::DetSetVector<GEMDigiSimLink>> linksToken_;
  const bool inTimeOnly_;
  const bool sharedSubgraphStore_;
};

GEMStripTruthHitIndexProducer::GEMStripTruthHitIndexProducer(edm::ParameterSet const& cfg)
    : graphToken_(consumes<truth::Graph>(cfg.getParameter<edm::InputTag>("src"))),
      rawGraphToken_(consumes<TruthGraph>(cfg.getParameter<edm::InputTag>("rawSrc"))),
      linksToken_(consumes<edm::DetSetVector<GEMDigiSimLink>>(cfg.getParameter<edm::InputTag>("gemDigiSimLinks"))),
      inTimeOnly_(cfg.getParameter<bool>("inTimeOnly")),
      sharedSubgraphStore_(cfg.getParameter<bool>("sharedSubgraphStore")) {
  produces<truth::LogicalGraphHitIndex>();
}

void GEMStripTruthHitIndexProducer::produce(edm::StreamID, edm::Event& event, edm::EventSetup const&) const {
  auto const& graph = event.get(graphToken_);
  auto const& rawGraph = event.get(rawGraphToken_);

  truth::LogicalGraphHitIndexBuilder builder(graph.nParticles(), sharedSubgraphStore_);

  // particle <-> SimTrack, and the parent -> child links of the subgraphs: as in
  // TruthLogicalGraphHitIndexProducer::fillTrackToParticleMap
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

  // GEM strips: (eta partition, strip) cells, unit weight
  builder.setCellKeyed(truth::HitChannel::Muon, true);
  auto const links = event.getHandle(linksToken_);
  if (links.isValid()) {
    for (auto const& detSet : *links) {
      for (auto const& link : detSet) {
        if (inTimeOnly_ && link.getBx() != 0)
          continue;
        builder.addHit(truth::HitChannel::Muon,
                       link.getEventId().rawId(),
                       link.getTrackId(),
                       detSet.detId(),
                       1.f,
                       static_cast<uint32_t>(link.getStrip()));
      }
    }
  } else {
    edm::LogWarning("GEMStripTruthHitIndexProducer") << "GEM digi sim links not found: the Muon channel is empty";
  }

  event.put(std::make_unique<truth::LogicalGraphHitIndex>(builder.finish()));
}

void GEMStripTruthHitIndexProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("src", edm::InputTag("truthLogicalGraphProducer"));
  desc.add<edm::InputTag>("rawSrc", edm::InputTag("mix"))
      ->setComment("Raw TruthGraph of the mixing (signal + pileup), for the particle <-> SimTrack map");
  desc.add<edm::InputTag>("gemDigiSimLinks", edm::InputTag("simMuonGEMDigis", "GEM"));
  desc.add<bool>("inTimeOnly", false)
      ->setComment("Keep only the links of BX 0. Off: an out-of-time particle is not in the graph anyway");
  desc.add<bool>("sharedSubgraphStore", true);
  descriptions.add("gemStripTruthHitIndexProducer", desc);
}

DEFINE_FWK_MODULE(GEMStripTruthHitIndexProducer);
