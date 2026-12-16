"""
trackerMuonME0Eff_cff.py
──────────────────────────────────────────────────────────────────────────────
TrackerMuonME0EfficiencyAnalyzer (GenAnalysis/GenAnalyser, pre6 port): muon-level efficiency
(TTree genMuons) and fake rate (TTree trackerMuons) of the tracker muons with a
truth-matched ME0 segment and of the PF subsets (pfAlgoIsMuon, isPFMuon), with the
truth-graph associators. Same module as ana_nominal of crab_ME0MuonScan, so the
output (<label>/genMuons, <label>/trackerMuons) is read by crab_ME0MuonScan/me0_eff_fake.py.

    from GenAnalysis.GenAnalyser.trackerMuonME0Eff_cff import addTrackerMuonME0Eff
    addTrackerMuonME0Eff(process)          # into the existing TFileService
──────────────────────────────────────────────────────────────────────────────
"""

import FWCore.ParameterSet.Config as cms

trackerMuonME0Eff = cms.EDAnalyzer(
    "TrackerMuonME0EfficiencyAnalyzer",
    muonMinPt             = cms.double(0.3),
    verbose               = cms.untracked.bool(False),
    printSegmentFeatures  = cms.untracked.bool(False),   # stdout per gen muon: off in production
    src                   = cms.InputTag("truthLogicalGraphProducer"),
    recoMuons             = cms.InputTag("muons"),        # final muons: isPFMuon after PF-TICL
    tracks                = cms.InputTag("generalTracks"),
    gemSegments           = cms.InputTag("gemSegments"),
    trackTruthToReco      = cms.InputTag("allTrackToTruthBranchAssociators", "generalTracksTruthToReco"),
    gemSegmentTruthToReco = cms.InputTag("allGEMSegmentToTruthBranchAssociators", "gemSegmentsTruthToReco"),
    # purity criterion (2026-12-11): associated if reco purity >= minPurity (0 = any shared hit, as before)
    trackRecoToTruth      = cms.InputTag("allTrackToTruthBranchAssociators", "generalTracksRecoToTruthFixed"),
    gemSegmentRecoToTruth = cms.InputTag("allGEMSegmentToTruthBranchAssociators", "gemSegmentsRecoToTruthFixed"),
    minPurity             = cms.double(0.6),
    # ME0 muon ID of the TICL muon pass (me0id* branches; -2 if the ValueMaps are missing)
    me0idCategory         = cms.InputTag("ticlCandidate", "muonIDCategory"),
    me0idAccepted         = cms.InputTag("ticlCandidate", "muonIDAccepted"),
    me0idScore            = cms.InputTag("ticlCandidate", "muonIDScore"),
    me0idWP               = cms.InputTag("ticlCandidate", "muonIDWP"),
    me0idKFNValidHits     = cms.InputTag("ticlCandidate", "muonIDKFNValidHits"),
)


def addTrackerMuonME0Eff(process, outputFile=None, label="ana_nominal", **overrides):
    """Add the analyzer in its own path; without outputFile it writes into the existing TFileService."""
    if outputFile is not None or not hasattr(process, "TFileService"):
        process.TFileService = cms.Service("TFileService", fileName=cms.string(outputFile or "muon_eff.root"))
    setattr(process, label, trackerMuonME0Eff.clone(**overrides))
    path = cms.Path(getattr(process, label))
    setattr(process, label + "Path", path)
    if process.schedule is not None:
        process.schedule.append(path)
    return getattr(process, label)
