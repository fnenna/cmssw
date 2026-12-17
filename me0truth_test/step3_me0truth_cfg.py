"""Step3 RECO + truth associators (GEM segments on the strip-level hit index) + ME0TruthNtuplizer.

step3_RECO_cfg.py is made once by setup_configs.sh (me0id or plain).

Options:
  inputFiles=...  maxEvents=...
  gemStripTruth=1|0   GEM-segment truth keyed by strip (1, default) or by eta partition (0)
  oldAnalyzer=1|0     also TrackerMuonME0EfficiencyAnalyzer (GenAnalysis/GenAnalyser), if installed
  recoContent=none|slim  none (default): only the ntuple; slim: also step3.root with the products
                      needed to redo the muon / PF / truth analysis without the RECO (~10 MB/event)
Output: me0_truth.root (me0truth/trackerMuons, me0truth/genMuons [, ana_nominal/..., ana_anyhit/...])

Local test:
  cmsRun step3_me0truth_cfg.py inputFiles=root://.../step2_1.root maxEvents=2
"""

import importlib.util
import os

import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

_here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()

options = VarParsing("analysis")
options.register("gemStripTruth", 1, VarParsing.multiplicity.singleton, VarParsing.varType.int,
                 "GEM-segment truth keyed by strip (1) or by eta partition (0)")
options.register("muonSegments", 1, VarParsing.multiplicity.singleton, VarParsing.varType.int,
                 "also associate every DT / CSC / GEM segment (mseg* branches)")
options.register("oldAnalyzer", 0, VarParsing.multiplicity.singleton, VarParsing.varType.int,
                 "also run TrackerMuonME0EfficiencyAnalyzer")
options.register("recoContent", "none", VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "content of step3.root: none or slim")
options.parseArguments()

_spec = importlib.util.spec_from_file_location("step3_RECO_cfg", os.path.join(_here, "step3_RECO_cfg.py"))
_step3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_step3)
process = _step3.process

if options.inputFiles:
    process.source.fileNames = cms.untracked.vstring(options.inputFiles)
process.maxEvents.input = options.maxEvents
process.MessageLogger.cerr.FwkReport.reportEvery = 10

# Truth associators: only the offline track and GEM-segment ones
process.schedule.remove(process.truthGraphAssociatorsPath)
process.truthGraphAssociatorsPath = cms.Path(
    process.truthBranchTargets
    + process.allTrackToTruthBranchAssociators
    + process.allGEMSegmentToTruthBranchAssociators
)
process.schedule.append(process.truthGraphAssociatorsPath)

# Output: only the ntuple, or a slim RECO to redo the analysis without the RECO
SLIM_CONTENT = [
    "drop *",
    "keep recoTracks_generalTracks_*_*",
    "keep recoTrackExtras_generalTracks_*_*",
    "keep recoMuons_muons_*_*",
    "keep recoMuons_muons1stStep_*_*",
    "keep *_gemSegments_*_*",
    "keep *_ticlCandidate_*_*",
    "keep *_pfTICL_*_*",
    "keep recoPFCandidates_particleFlow__*",
    "keep *_genParticles_*_*",
    "keep *_ticlTrackstersKalmanFilter_*_*",
    "drop *_ticlTrackstersKalmanFilter_KFHits_*",
    "keep *_truthLogicalGraphProducer_*_*",
    "keep *_allTrackToTruthBranchAssociators_*_*",
    "keep *_allGEMSegmentToTruthBranchAssociators_*_*",
    "keep *_dt4DSegments_*_*",
    "keep *_cscSegments_*_*",
    "keep *_allMuonSegmentToTruthBranchAssociators_*_*",
]
if options.recoContent == "none":
    process.schedule.remove(process.FEVTDEBUGHLToutput_step)
elif options.recoContent == "slim":
    process.FEVTDEBUGHLToutput.outputCommands = cms.untracked.vstring(*SLIM_CONTENT)
else:
    raise ValueError("recoContent must be none or slim, not %r" % options.recoContent)

from GenAnalysis.ME0Truth.me0Truth_cff import addME0Truth
addME0Truth(process, "me0_truth.root", gemStripTruth=bool(options.gemStripTruth),
            muonSegments=bool(options.muonSegments))

if options.oldAnalyzer:
    from GenAnalysis.GenAnalyser.trackerMuonME0Eff_cff import addTrackerMuonME0Eff
    # ana_nominal: purity >= 0.6 (default); ana_anyhit: any shared hit, the criterion of the old plots
    addTrackerMuonME0Eff(process, label="ana_nominal", printSegmentFeatures=False,
                         gemSegments=("gemSegments", "", "RECO"))
    addTrackerMuonME0Eff(process, label="ana_anyhit", printSegmentFeatures=False,
                         gemSegments=("gemSegments", "", "RECO"), minPurity=0.)

print("[step3_me0truth_cfg] GEM segment hit index: %s"
      % process.allGEMSegmentToTruthBranchAssociators.hitIndex.value())
