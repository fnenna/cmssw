// Original author: Felice Pantaleo (CERN) <felice.pantaleo@cern.ch>

#include <array>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/EDGetToken.h"
#include "FWCore/Utilities/interface/InputTag.h"

#include "DataFormats/Common/interface/DetSetVector.h"
#include "DataFormats/DetId/interface/DetId.h"
#include "Geometry/CaloGeometry/interface/CaloGeometry.h"
#include "Geometry/HcalCommonData/interface/HcalHitRelabeller.h"
#include "Geometry/HcalTowerAlgo/interface/HcalGeometry.h"
#include "Geometry/Records/interface/CaloGeometryRecord.h"
#include "SimDataFormats/CaloHit/interface/PCaloHit.h"
#include "SimDataFormats/DigiSimLinks/interface/DTDigiSimLinkCollection.h"
#include "SimDataFormats/GEMDigiSimLink/interface/GEMDigiSimLink.h"
#include "SimDataFormats/RPCDigiSimLink/interface/RPCDigiSimLink.h"
#include "SimDataFormats/TrackerDigiSimLink/interface/PixelDigiSimLink.h"
#include "SimDataFormats/TrackerDigiSimLink/interface/StripDigiSimLink.h"
#include "SimDataFormats/TrackingHit/interface/SimHitCategory.h"
#include "SimDataFormats/CaloAnalysis/interface/MtdSimLayerCluster.h"
#include "SimDataFormats/CaloAnalysis/interface/MtdSimLayerClusterFwd.h"
#include "SimDataFormats/EncodedEventId/interface/EncodedEventId.h"
#include "DataFormats/ForwardDetId/interface/BTLDetId.h"
#include "DataFormats/ForwardDetId/interface/ETLDetId.h"
#include "DataFormats/ForwardDetId/interface/MTDDetId.h"
#include "Geometry/MTDCommonData/interface/MTDTopologyMode.h"
#include "Geometry/MTDGeometryBuilder/interface/MTDTopology.h"
#include "Geometry/Records/interface/MTDTopologyRcd.h"

#include "SimDataFormats/TruthInfo/interface/Graph.h"
#include "SimDataFormats/TruthInfo/interface/LogicalGraphHitIndex.h"
#include "PhysicsTools/TruthInfo/interface/LogicalGraphHitIndexBuilder.h"
#include "PhysicsTools/TruthInfo/interface/TrackerCells.h"
#include "SimDataFormats/TruthInfo/interface/TruthGraph.h"

#include "SimCalorimetry/HGCalAssociatorProducers/interface/DetIdRecHitMap.h"

namespace {

  uint32_t checkedTrackId(int64_t key) {
    if (key < 0 || key > static_cast<int64_t>(std::numeric_limits<uint32_t>::max()))
      return 0;

    return static_cast<uint32_t>(key);
  }

  // Map a config channel name to its HitChannel; false if unknown.
  bool channelFromName(std::string const& name, truth::HitChannel& out) {
    if (name == "Calo") {
      out = truth::HitChannel::Calo;
      return true;
    }
    if (name == "Tracker") {
      out = truth::HitChannel::Tracker;
      return true;
    }
    if (name == "MTD") {
      out = truth::HitChannel::MTD;
      return true;
    }
    if (name == "Muon") {
      out = truth::HitChannel::Muon;
      return true;
    }
    return false;
  }

  bool inputTagLooksLikeHcal(edm::InputTag const& tag) { return tag.instance().find("Hcal") != std::string::npos; }

}  // namespace

class TruthLogicalGraphHitIndexProducer : public edm::global::EDProducer<> {
public:
  explicit TruthLogicalGraphHitIndexProducer(edm::ParameterSet const& cfg);
  ~TruthLogicalGraphHitIndexProducer() override = default;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::StreamID, edm::Event&, edm::EventSetup const&) const override;

  void fillTrackToParticleMap(truth::Graph const& graph,
                              TruthGraph const& rawGraph,
                              truth::LogicalGraphHitIndexBuilder& builder) const;

  void fillSimHits(edm::Event& event,
                   edm::EventSetup const& setup,
                   truth::LogicalGraphHitIndexBuilder& builder,
                   hgcal::DetIdRecHitMap const* recHitMap) const;

  void fillTrackerCells(edm::Event& event, truth::LogicalGraphHitIndexBuilder& builder) const;

  // Muon chambers (DT/CSC/RPC/GEM): the digi sim links, keyed by (DetId, cell) like the
  // tracker channel, the cell being the digi channel (DT wire, CSC/RPC/GEM strip).
  void fillMuonCells(edm::Event& event, truth::LogicalGraphHitIndexBuilder& builder) const;

  // MTD (BTL/ETL): fill the MTD channel from the MtdSimLayerClusters of every
  // interaction, one hit per (sensor module, cell, category) with its earliest time.
  void fillMtdHits(edm::Event& event, edm::EventSetup const& setup, truth::LogicalGraphHitIndexBuilder& builder) const;

  // The HCAL constants for HcalHitRelabeller, or nullptr when the relabelling is off.
  HcalDDDRecConstants const* hcalConstants(edm::EventSetup const& setup) const;

  edm::EDGetTokenT<truth::Graph> graphToken_;
  edm::EDGetTokenT<TruthGraph> rawGraphToken_;
  edm::EDGetTokenT<hgcal::DetIdRecHitMap> recHitMapToken_;

  std::vector<edm::InputTag> simHitTags_;
  std::vector<edm::EDGetTokenT<std::vector<PCaloHit>>> simHitTokens_;

  // Per-cell truth of the tracker, written by the digitizer: (channel, trackId,
  // eventId, charge fraction).
  std::vector<edm::InputTag> digiSimLinkTags_;
  std::vector<edm::EDGetTokenT<edm::DetSetVector<PixelDigiSimLink>>> digiSimLinkTokens_;
  // One warning per job per collection that is missing from the input.
  mutable std::vector<std::once_flag> digiSimLinkWarned_;
  // Per-cell truth of the muon chambers, written by their digitizers. An empty InputTag
  // skips a subdetector; one warning per job per collection that is missing.
  edm::InputTag dtDigiSimLinkTag_, cscDigiSimLinkTag_, rpcDigiSimLinkTag_, gemDigiSimLinkTag_;
  edm::EDGetTokenT<DTDigiSimLinkCollection> dtDigiSimLinkToken_;
  edm::EDGetTokenT<edm::DetSetVector<StripDigiSimLink>> cscDigiSimLinkToken_;
  edm::EDGetTokenT<edm::DetSetVector<RPCDigiSimLink>> rpcDigiSimLinkToken_;
  edm::EDGetTokenT<edm::DetSetVector<GEMDigiSimLink>> gemDigiSimLinkToken_;
  mutable std::array<std::once_flag, 4> muonDigiSimLinkWarned_;

  edm::EDGetTokenT<MtdSimLayerClusterCollection> mtdSimLayerClusterToken_;
  edm::ESGetToken<MTDTopology, MTDTopologyRcd> mtdTopologyToken_;

  edm::ESGetToken<CaloGeometry, CaloGeometryRecord> geomToken_;

  std::array<bool, truth::kNumHitChannels> fillChannel_{};

  // Convert the HCAL simulation DetIds to reco DetIds with HcalHitRelabeller.
  bool doHcalRelabelling_ = true;
  bool sharedSubgraphStore_ = false;
};

TruthLogicalGraphHitIndexProducer::TruthLogicalGraphHitIndexProducer(edm::ParameterSet const& cfg)
    : graphToken_(consumes<truth::Graph>(cfg.getParameter<edm::InputTag>("src"))),
      rawGraphToken_(consumes<TruthGraph>(cfg.getParameter<edm::InputTag>("rawSrc"))),
      recHitMapToken_(consumes<hgcal::DetIdRecHitMap>(cfg.getParameter<edm::InputTag>("recHitMap"))),
      simHitTags_(cfg.getParameter<std::vector<edm::InputTag>>("simHitCollections")),
      digiSimLinkTags_(cfg.getParameter<std::vector<edm::InputTag>>("trackerDigiSimLinks")),
      dtDigiSimLinkTag_(cfg.getParameter<edm::InputTag>("dtDigiSimLinks")),
      cscDigiSimLinkTag_(cfg.getParameter<edm::InputTag>("cscDigiSimLinks")),
      rpcDigiSimLinkTag_(cfg.getParameter<edm::InputTag>("rpcDigiSimLinks")),
      gemDigiSimLinkTag_(cfg.getParameter<edm::InputTag>("gemDigiSimLinks")),
      geomToken_(esConsumes<CaloGeometry, CaloGeometryRecord>()),
      doHcalRelabelling_(cfg.getParameter<bool>("doHcalRelabelling")),
      sharedSubgraphStore_(cfg.getParameter<bool>("sharedSubgraphStore")) {
  simHitTokens_.reserve(simHitTags_.size());
  for (auto const& tag : simHitTags_) {
    simHitTokens_.push_back(consumes<std::vector<PCaloHit>>(tag));
  }

  digiSimLinkTokens_.reserve(digiSimLinkTags_.size());
  for (auto const& tag : digiSimLinkTags_) {
    digiSimLinkTokens_.push_back(consumes<edm::DetSetVector<PixelDigiSimLink>>(tag));
  }
  digiSimLinkWarned_ = std::vector<std::once_flag>(digiSimLinkTags_.size());

  if (!dtDigiSimLinkTag_.label().empty())
    dtDigiSimLinkToken_ = consumes<DTDigiSimLinkCollection>(dtDigiSimLinkTag_);
  if (!cscDigiSimLinkTag_.label().empty())
    cscDigiSimLinkToken_ = consumes<edm::DetSetVector<StripDigiSimLink>>(cscDigiSimLinkTag_);
  if (!rpcDigiSimLinkTag_.label().empty())
    rpcDigiSimLinkToken_ = consumes<edm::DetSetVector<RPCDigiSimLink>>(rpcDigiSimLinkTag_);
  if (!gemDigiSimLinkTag_.label().empty())
    gemDigiSimLinkToken_ = consumes<edm::DetSetVector<GEMDigiSimLink>>(gemDigiSimLinkTag_);

  mtdSimLayerClusterToken_ =
      consumes<MtdSimLayerClusterCollection>(cfg.getParameter<edm::InputTag>("mtdSimLayerClusters"));

  for (auto const& name : cfg.getParameter<std::vector<std::string>>("subdetectors")) {
    truth::HitChannel channel;
    if (channelFromName(name, channel))
      fillChannel_[static_cast<std::size_t>(channel)] = true;
    else
      edm::LogWarning("TruthLogicalGraphHitIndexProducer")
          << "Unknown subdetector channel '" << name << "'; ignoring it.";
  }
  if (fillChannel_[static_cast<std::size_t>(truth::HitChannel::MTD)])
    mtdTopologyToken_ = esConsumes<MTDTopology, MTDTopologyRcd>();

  produces<truth::LogicalGraphHitIndex>();
}

void TruthLogicalGraphHitIndexProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;

  desc.add<edm::InputTag>("src", edm::InputTag("truthLogicalGraphProducer"));
  desc.add<edm::InputTag>("rawSrc", edm::InputTag("truthGraphProducer"));
  desc.add<edm::InputTag>("recHitMap", edm::InputTag("detIdToRecHitMapProducer"));

  desc.add<std::vector<std::string>>("subdetectors", {"Calo", "Tracker", "MTD", "Muon"})
      ->setComment(
          "Detector channels to fill (subdetector selection): any of Calo, Tracker, MTD, Muon. Each reads its "
          "own per-subdetector hit collections below; channels left out of this list stay empty in the index.");

  // The same calorimeter list TruthLogicalGraphProducer prunes on. The pruner deletes
  // any SIM particle whose subgraph carries no hit in the collections IT reads, so a
  // shorter list here leaves a kept particle with an empty footprint: a barrel particle
  // would show zero calorimeter hits and every per-cell fraction over it would be wrong.
  // Keep the two defaults equal.
  desc.add<std::vector<edm::InputTag>>("simHitCollections",
                                       {edm::InputTag("g4SimHits", "HGCHitsEE"),
                                        edm::InputTag("g4SimHits", "HGCHitsHEfront"),
                                        edm::InputTag("g4SimHits", "HGCHitsHEback"),
                                        edm::InputTag("g4SimHits", "EcalHitsEB"),
                                        edm::InputTag("g4SimHits", "HcalHits")});

  desc.add<std::vector<edm::InputTag>>(
          "trackerDigiSimLinks",
          {edm::InputTag("simSiPixelDigis", "Pixel"), edm::InputTag("simSiPixelDigis", "Tracker")})
      ->setComment(
          "Digi sim links of the tracker, the inner one and the outer one. The tracker truth is keyed by "
          "(module, cell) and comes from these alone, which is what separates two particles crossing one module. "
          "A module no links product covers carries no tracker truth");
  // The muon truth is keyed by (DetId, cell), like the tracker one: a muon DetId names a DT
  // or CSC layer, or an RPC or GEM eta partition, and the cell is the digi channel the sim
  // link carries, which is what separates two particles crossing one layer.
  desc.add<edm::InputTag>("dtDigiSimLinks", edm::InputTag("simMuonDTDigis"))
      ->setComment("DT digi sim links, keyed by (layer, wire). Empty: no DT truth");
  desc.add<edm::InputTag>("cscDigiSimLinks", edm::InputTag("simMuonCSCDigis", "MuonCSCStripDigiSimLinks"))
      ->setComment("CSC strip digi sim links, keyed by (layer, strip). Empty: no CSC truth");
  desc.add<edm::InputTag>("rpcDigiSimLinks", edm::InputTag("simMuonRPCDigis", "RPCDigiSimLink"))
      ->setComment("RPC digi sim links, keyed by (roll, strip). Empty: no RPC truth");
  desc.add<edm::InputTag>("gemDigiSimLinks", edm::InputTag("simMuonGEMDigis", "GEM"))
      ->setComment("GEM (GE0, GE1/1, GE2/1) digi sim links, keyed by (eta partition, strip). Empty: no GEM truth");

  desc.add<bool>("doHcalRelabelling", true)
      ->setComment(
          "Apply HcalHitRelabeller to the HCAL simulation DetIds, which are in packed test numbering, so the index "
          "stores the reco HcalDetIds the association matches on. Affects the HCAL collections only.");

  desc.add<bool>("sharedSubgraphStore", true)
      ->setComment(
          "Store each hit once, ordered so that a particle's subtree is a contiguous range, instead of copying every "
          "descendant's hits into each ancestor's aggregate, which cuts the index from 445 to 202 kB/event on ttbar. "
          "LogicalGraphHitIndex::subgraphHits returns a single span, so under this layout it is empty for a "
          "GEN-only particle, whose subgraph spans several ranges: a consumer that can be handed any particle uses "
          "truth::SubgraphHitView, which is correct in both layouts. Set false to write the materialised layout. "
          "Reading either layout is automatic.");

  desc.add<edm::InputTag>("mtdSimLayerClusters", edm::InputTag("mix", "MergedMtdTruthLC"))
      ->setComment(
          "MtdSimLayerCluster collection (BTL/ETL), keyed by (EncodedEventId, SimTrack trackId). The MTD "
          "channel is cell keyed: detId is the sensor module, recHitIndex the cell as "
          "category << 24 | row << 16 | col. Bits 0 to 23 are the (row, col) of an FTLCluster pixel on "
          "that module, so a consumer masks the category before it compares with a reco pixel.");

  descriptions.addWithDefaultLabel(desc);
}

void TruthLogicalGraphHitIndexProducer::produce(edm::StreamID, edm::Event& event, edm::EventSetup const& setup) const {
  auto const& graph = event.get(graphToken_);
  auto const& rawGraph = event.get(rawGraphToken_);

  edm::Handle<hgcal::DetIdRecHitMap> hRecHitMap;
  event.getByToken(recHitMapToken_, hRecHitMap);
  auto const* recHitMap = hRecHitMap.isValid() ? &(*hRecHitMap) : nullptr;

  truth::LogicalGraphHitIndexBuilder builder(graph.nParticles(), sharedSubgraphStore_);

  fillTrackToParticleMap(graph, rawGraph, builder);

  // Each subdetector channel is filled only when selected (see "subdetectors").
  if (fillChannel_[static_cast<std::size_t>(truth::HitChannel::Calo)])
    fillSimHits(event, setup, builder, recHitMap);
  if (fillChannel_[static_cast<std::size_t>(truth::HitChannel::Tracker)]) {
    // The tracker truth is keyed by (module, cell) and comes from the digi sim links
    // alone: a tracker DetId names a module, and the cell is what separates two
    // particles crossing one.
    builder.setCellKeyed(truth::HitChannel::Tracker, true);
    fillTrackerCells(event, builder);
  }
  if (fillChannel_[static_cast<std::size_t>(truth::HitChannel::Muon)]) {
    // The muon truth is keyed by (DetId, cell) and comes from the digi sim links alone,
    // as the tracker one.
    builder.setCellKeyed(truth::HitChannel::Muon, true);
    fillMuonCells(event, builder);
  }
  if (fillChannel_[static_cast<std::size_t>(truth::HitChannel::MTD)]) {
    builder.setCellKeyed(truth::HitChannel::MTD, true);
    fillMtdHits(event, setup, builder);
  }

  auto output = std::make_unique<truth::LogicalGraphHitIndex>(builder.finish());
  if (sharedSubgraphStore_ && !builder.usedSharedStore()) {
    // The materialised layout stores each hit once PER ANCESTOR, and on a large event
    // that can exceed ROOT's 1 GiB single-object limit and kill the output module. A
    // silent fallback shows up only as a crash three modules away, on heavy-ion events
    // (cms-sw/cmssw#51638), so the fallback is always announced.
    edm::LogWarning("LogicalGraphHitIndexProducer")
        << "shared subgraph store requested but the hit-carrying particles do not form a forest; "
           "fell back to the MATERIALISED layout, which duplicates every hit per ancestor. On a "
           "high-multiplicity event this can exceed ROOT's 1 GiB single-object limit at output.";
  }
  event.put(std::move(output));
}

void TruthLogicalGraphHitIndexProducer::fillTrackToParticleMap(truth::Graph const& graph,
                                                               TruthGraph const& rawGraph,
                                                               truth::LogicalGraphHitIndexBuilder& builder) const {
  for (uint32_t particleId = 0; particleId < graph.nParticles(); ++particleId) {
    auto const& particle = graph.particles()[particleId];
    if (!particle.hasSim())
      continue;

    const int32_t simNode = particle.simNode;
    if (simNode < 0)
      continue;

    const uint32_t simNodeU32 = static_cast<uint32_t>(simNode);
    if (simNodeU32 >= rawGraph.nNodes())
      continue;

    auto const& ref = rawGraph.nodeRef(simNodeU32);
    if (ref.kind() != TruthGraph::NodeKind::SimTrack)
      continue;

    const uint32_t trackId = checkedTrackId(ref.key());
    if (trackId == 0)
      continue;

    builder.setSimTrackForParticle(particleId, rawGraph.nodeEventId(simNodeU32), trackId);
  }

  for (uint32_t parentId = 0; parentId < graph.nParticles(); ++parentId) {
    for (const uint32_t vertexId : graph.decayVertices(parentId)) {
      if (vertexId >= graph.nVertices())
        continue;
      for (const uint32_t childId : graph.outgoingParticles(vertexId))
        builder.addParticleChild(parentId, childId);
    }
  }
}

HcalDDDRecConstants const* TruthLogicalGraphHitIndexProducer::hcalConstants(edm::EventSetup const& setup) const {
  if (!doHcalRelabelling_)
    return nullptr;
  auto const* hcalGeometry =
      static_cast<HcalGeometry const*>(setup.getData(geomToken_).getSubdetectorGeometry(DetId::Hcal, HcalEndcap));
  return hcalGeometry != nullptr ? hcalGeometry->topology().dddConstants() : nullptr;
}

void TruthLogicalGraphHitIndexProducer::fillSimHits(edm::Event& event,
                                                    edm::EventSetup const& setup,
                                                    truth::LogicalGraphHitIndexBuilder& builder,
                                                    hgcal::DetIdRecHitMap const* recHitMap) const {
  HcalDDDRecConstants const* const hcal = hcalConstants(setup);

  for (uint32_t tokenIndex = 0; tokenIndex < simHitTokens_.size(); ++tokenIndex) {
    auto const& token = simHitTokens_[tokenIndex];
    auto const& tag = simHitTags_[tokenIndex];

    edm::Handle<std::vector<PCaloHit>> hSimHits;
    event.getByToken(token, hSimHits);

    if (!hSimHits.isValid()) {
      edm::LogWarning("TruthLogicalGraphHitIndexProducer")
          << "Missing PCaloHit collection " << tag.encode() << ". Skipping it.";
      continue;
    }

    HcalDDDRecConstants const* const relabel = inputTagLooksLikeHcal(tag) ? hcal : nullptr;

    for (auto const& simHit : *hSimHits) {
      const int geantTrackId = simHit.geantTrackId();
      if (geantTrackId <= 0)
        continue;

      const uint32_t detId =
          relabel != nullptr ? HcalHitRelabeller::relabel(simHit.id(), relabel).rawId() : simHit.id();
      if (detId == 0)
        continue;

      uint32_t recHitIndex = truth::LogicalGraphHitIndex::Hit::kInvalidRecHitIndex;

      if (recHitMap != nullptr) {
        const auto it = recHitMap->find(detId);
        if (it != recHitMap->end()) {
          recHitIndex = it->second;
        }
      }

      builder.addHit(truth::HitChannel::Calo,
                     simHit.eventId().rawId(),
                     static_cast<uint32_t>(geantTrackId),
                     detId,
                     simHit.energy(),
                     recHitIndex);
    }
  }
}

void TruthLogicalGraphHitIndexProducer::fillTrackerCells(edm::Event& event,
                                                         truth::LogicalGraphHitIndexBuilder& builder) const {
  for (uint32_t tokenIndex = 0; tokenIndex < digiSimLinkTokens_.size(); ++tokenIndex) {
    edm::Handle<edm::DetSetVector<PixelDigiSimLink>> hLinks;
    event.getByToken(digiSimLinkTokens_[tokenIndex], hLinks);

    if (!hLinks.isValid()) {
      std::call_once(digiSimLinkWarned_[tokenIndex], [this, tokenIndex]() {
        edm::LogWarning("TruthLogicalGraphHitIndexProducer")
            << "Missing digi sim links " << digiSimLinkTags_[tokenIndex].encode()
            << ". The modules they cover carry no tracker truth for this job.";
      });
      continue;
    }

    for (auto const& detSet : *hLinks) {
      for (auto const& link : detSet) {
        // The energy of a cell-keyed hit is the charge fraction the digitizer recorded
        // for this particle on this cell. The tracker metric counts cells, so the value
        // is informational, but it must be positive or the builder drops the hit.
        const float fraction = link.fraction() > 0.f ? link.fraction() : 1.f;
        builder.addHit(truth::HitChannel::Tracker,
                       link.eventId().rawId(),
                       link.SimTrackId(),
                       detSet.detId(),
                       fraction,
                       static_cast<uint32_t>(link.channel()));
      }
    }
  }
}

void TruthLogicalGraphHitIndexProducer::fillMuonCells(edm::Event& event,
                                                      truth::LogicalGraphHitIndexBuilder& builder) const {
  auto warnMissing = [this](std::size_t index, edm::InputTag const& tag) {
    std::call_once(muonDigiSimLinkWarned_[index], [&tag]() {
      edm::LogWarning("TruthLogicalGraphHitIndexProducer")
          << "Missing digi sim links " << tag.encode() << ". Their chambers carry no muon truth for this job.";
    });
  };
  // The energy of a cell-keyed hit is informational: the muon metric counts cells. It
  // must be positive or the builder drops the hit.

  // DT: (layer, wire)
  if (!dtDigiSimLinkToken_.isUninitialized()) {
    auto const links = event.getHandle(dtDigiSimLinkToken_);
    if (!links.isValid()) {
      warnMissing(0, dtDigiSimLinkTag_);
    } else {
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
    }
  }

  // CSC: (layer, strip)
  if (!cscDigiSimLinkToken_.isUninitialized()) {
    auto const links = event.getHandle(cscDigiSimLinkToken_);
    if (!links.isValid()) {
      warnMissing(1, cscDigiSimLinkTag_);
    } else {
      for (auto const& detSet : *links)
        for (auto const& link : detSet)
          builder.addHit(truth::HitChannel::Muon,
                         link.eventId().rawId(),
                         link.SimTrackId(),
                         detSet.detId(),
                         1.f,
                         static_cast<uint32_t>(link.channel()));
    }
  }

  // RPC: (roll, strip)
  if (!rpcDigiSimLinkToken_.isUninitialized()) {
    auto const links = event.getHandle(rpcDigiSimLinkToken_);
    if (!links.isValid()) {
      warnMissing(2, rpcDigiSimLinkTag_);
    } else {
      for (auto const& detSet : *links)
        for (auto const& link : detSet)
          builder.addHit(truth::HitChannel::Muon,
                         link.getEventId().rawId(),
                         link.getTrackId(),
                         detSet.detId(),
                         1.f,
                         static_cast<uint32_t>(link.getStrip()));
    }
  }

  // GEM (GE0, GE1/1, GE2/1): (eta partition, strip)
  if (!gemDigiSimLinkToken_.isUninitialized()) {
    auto const links = event.getHandle(gemDigiSimLinkToken_);
    if (!links.isValid()) {
      warnMissing(3, gemDigiSimLinkTag_);
    } else {
      for (auto const& detSet : *links)
        for (auto const& link : detSet)
          builder.addHit(truth::HitChannel::Muon,
                         link.getEventId().rawId(),
                         link.getTrackId(),
                         detSet.detId(),
                         1.f,
                         static_cast<uint32_t>(link.getStrip()));
    }
  }
}

void TruthLogicalGraphHitIndexProducer::fillMtdHits(edm::Event& event,
                                                    edm::EventSetup const& setup,
                                                    truth::LogicalGraphHitIndexBuilder& builder) const {
  edm::Handle<MtdSimLayerClusterCollection> hClusters;
  event.getByToken(mtdSimLayerClusterToken_, hClusters);
  if (!hClusters.isValid())
    return;

  // A BTL sim hit carries the DetId of its crystal, while a reco cluster carries the
  // sensor module; the crystal layout of the topology maps one to the other, as
  // MTDGeomUtil::sensorModuleId does. An ETL sim hit already names its module.
  const auto crystalLayout =
      MTDTopologyMode::crysLayoutFromTopoMode(setup.getData(mtdTopologyToken_).getMTDTopologyMode());

  for (auto const& cluster : *hClusters) {
    // Every interaction: the graph keys its particles by (EncodedEventId, trackId), as
    // the other channels do.
    const uint64_t eventId = cluster.eventId().rawId();
    const auto trackId = static_cast<uint32_t>(cluster.particleId());
    const uint32_t category = cluster.hitProdType();
    const auto energies = cluster.hits_and_energies();
    const auto times = cluster.hits_and_times();
    for (std::size_t i = 0; i < energies.size(); ++i) {
      // Packed as the sim DetId << 32 | row << 16 | col, the row and col are 8 bits each.
      const uint64_t packed = energies[i].first;
      const MTDDetId simId(static_cast<uint32_t>(packed >> 32));
      const uint32_t moduleId = simId.mtdSubDetector() == MTDDetId::BTL
                                    ? BTLDetId(simId.rawId()).geographicalId(crystalLayout).rawId()
                                    : ETLDetId(simId.rawId()).geographicalId().rawId();
      using Hit = truth::LogicalGraphHitIndex::Hit;
      static_assert(SimHitCategory::nCategoriesMTD <= (1u << (32 - Hit::kMtdCategoryShift)));
      const uint32_t cell = category << Hit::kMtdCategoryShift | (static_cast<uint32_t>(packed) & Hit::kMtdCellMask);
      builder.addTimedHit(
          truth::HitChannel::MTD, eventId, trackId, moduleId, energies[i].second, cell, times[i].second);
    }
  }
}

DEFINE_FWK_MODULE(TruthLogicalGraphHitIndexProducer);
