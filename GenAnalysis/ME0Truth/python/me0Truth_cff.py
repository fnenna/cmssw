"""ME0 truth: strip-level GEM truth for the GEM-segment associator, and the ME0TruthNtuplizer.

    from GenAnalysis.ME0Truth.me0Truth_cff import addME0Truth
    addME0Truth(process, "me0_truth.root")

The job must already schedule the truth associators (customiseTruthGraphAssociators, or a
Path with truthBranchTargets + allTrackToTruthBranchAssociators +
allGEMSegmentToTruthBranchAssociators), and read a step2 with the truth graph, the raw graph
(TruthGraph_mix) and the GEM digi sim links (FEVTDEBUGHLT).

gemStripTruth=True (default) points the GEM-segment associator to the hit index of
GEMStripTruthHitIndexProducer, keyed by (eta partition, strip). With False it keeps the
standard hit index, keyed by eta partition only (the association of the old ntuples).
"""

import FWCore.ParameterSet.Config as cms

gemStripTruthHitIndexProducer = cms.EDProducer(
    "GEMStripTruthHitIndexProducer",
    src=cms.InputTag("truthLogicalGraphProducer"),
    rawSrc=cms.InputTag("mix"),
    gemDigiSimLinks=cms.InputTag("simMuonGEMDigis", "GEM"),
    inTimeOnly=cms.bool(False),
    sharedSubgraphStore=cms.bool(True),
)

_trk = "allTrackToTruthBranchAssociators"
_seg = "allGEMSegmentToTruthBranchAssociators"

me0TruthNtuplizer = cms.EDAnalyzer(
    "ME0TruthNtuplizer",
    muonMinPt=cms.double(0.5),
    genMinAbsEta=cms.double(1.5),
    genMaxAbsEta=cms.double(3.2),
    src=cms.InputTag("truthLogicalGraphProducer"),
    muons=cms.InputTag("muons"),  # final muons: isPFMuon after PF-TICL
    tracks=cms.InputTag("generalTracks"),
    gemSegments=cms.InputTag("gemSegments"),
    trackRecoToTruthFixed=cms.InputTag(_trk, "generalTracksRecoToTruthFixed"),
    trackRecoToTruthAdaptiveNominal=cms.InputTag(_trk, "generalTracksRecoToTruthAdaptiveNominal"),
    trackRecoToTruthAdaptiveTight=cms.InputTag(_trk, "generalTracksRecoToTruthAdaptiveTight"),
    trackTruthToReco=cms.InputTag(_trk, "generalTracksTruthToReco"),
    segmentRecoToTruthFixed=cms.InputTag(_seg, "gemSegmentsRecoToTruthFixed"),
    segmentRecoToTruthAdaptiveNominal=cms.InputTag(_seg, "gemSegmentsRecoToTruthAdaptiveNominal"),
    segmentTruthToReco=cms.InputTag(_seg, "gemSegmentsTruthToReco"),
    # ME0 muon ID of the TICL muon pass (-2 if the ValueMaps are missing)
    me0idCategory=cms.InputTag("ticlCandidate", "muonIDCategory"),
    me0idAccepted=cms.InputTag("ticlCandidate", "muonIDAccepted"),
    me0idScore=cms.InputTag("ticlCandidate", "muonIDScore"),
    me0idWP=cms.InputTag("ticlCandidate", "muonIDWP"),
    me0idKFNValidHits=cms.InputTag("ticlCandidate", "muonIDKFNValidHits"),
)


def addME0Truth(process, outputFile=None, label="me0truth", gemStripTruth=True, **overrides):
    """Add the ntuplizer in its own Path (the strip hit index runs on demand from a Task)."""
    if not hasattr(process, _seg):
        raise RuntimeError("addME0Truth: %s is not in the process: load the truth associators first" % _seg)
    if outputFile is not None or not hasattr(process, "TFileService"):
        process.TFileService = cms.Service("TFileService", fileName=cms.string(outputFile or "me0_truth.root"))
    tasks = []
    if gemStripTruth:
        process.gemStripTruthHitIndexProducer = gemStripTruthHitIndexProducer.clone()
        getattr(process, _seg).hitIndex = cms.InputTag("gemStripTruthHitIndexProducer")
        tasks.append(process.gemStripTruthHitIndexProducer)
    setattr(process, label, me0TruthNtuplizer.clone(**overrides))
    path = cms.Path(getattr(process, label), cms.Task(*tasks))
    setattr(process, label + "Path", path)
    if process.schedule is not None:
        process.schedule.append(path)
    return getattr(process, label)
