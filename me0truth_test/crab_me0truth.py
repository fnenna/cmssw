# ─────────────────────────────────────────────────────────────────────────────
# CRAB: pre6 step3 (HGCAL KF + TICL ME0 muon ID) + truth associators with the strip-level GEM
# truth + ME0TruthNtuplizer (+ the old TrackerMuonME0EfficiencyAnalyzer) on the PU200 step2 files
# of the pre3_graph production (T2_IT_Bari). The step2 lists are those of pre6_port/crab_me0id.
#
#   cmsenv; ./setup_configs.sh me0id                      # once: makes step3_RECO_cfg.py
#   SAMPLE=TTbar  crab submit -c crab_me0truth.py
#   SAMPLE=BsMuMu crab submit -c crab_me0truth.py
#   RECO_CONTENT=slim SAMPLE=... crab submit -c crab_me0truth.py  # also keep a slim step3.root
#
# Output per job: me0_truth_<job>.root with me0truth/{trackerMuons,genMuons} and
# ana_nominal/ (purity >= 0.6) and ana_anyhit/ (any shared hit) {trackerMuons,genMuons}; with RECO_CONTENT=slim also step3_<job>.root (~10 MB/event).
# ─────────────────────────────────────────────────────────────────────────────
import getpass
import os

from CRABClient.UserUtilities import config

_here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
_lists = os.environ.get(
    "STEP2_LISTS", "/eos/home-f/fnenna/cmsweek0926_truthGraphHackaton/ge0kf_check/pre6_port/crab_me0id/lists")

# name -> (step2 list, files per job: ~14 events per file with PU200, tag)
SAMPLES = {
    "TTbar": ("step2_TTbar_MuInME0_PU200_v1.txt", 5, "TTbar_MuInME0_PU200_v1"),
    "BsMuMu": ("step2_BsToMuMu_MuInME0_PU200_v1.txt", 5, "BsToMuMu_MuInME0_PU200_v1"),
}
NAME = os.environ.get("SAMPLE")
if NAME not in SAMPLES:
    raise RuntimeError("set SAMPLE to one of %s" % ", ".join(SAMPLES))
LIST, FILES_PER_JOB, TAG = SAMPLES[NAME]
RECO_CONTENT = os.environ.get("RECO_CONTENT", "none")
VERSION = os.environ.get("ME0TRUTH_TAG", "v1")

if not os.path.exists(os.path.join(_here, "step3_RECO_cfg.py")):
    raise RuntimeError("step3_RECO_cfg.py missing: run ./setup_configs.sh me0id first")
if "ticl_me0_muon_id" not in open(os.path.join(_here, "step3_RECO_cfg.py")).read():
    raise RuntimeError("step3_RECO_cfg.py made without the ME0 muon ID: run ./setup_configs.sh me0id")
if not os.path.exists(os.path.join(os.environ["CMSSW_BASE"], "src",
                                   "RecoTICL/Interpretation/data/ME0MuonID/me0_bdt_v1.onnx")):
    raise RuntimeError("ME0 BDT model not in $CMSSW_BASE/src: install.sh --with-me0id")

config = config()
config.General.requestName     = "ME0Truth_step3_%s_%s" % (VERSION, TAG)
config.General.workArea        = "crab_projects"
config.General.transferOutputs = True
config.General.transferLogs    = False

config.JobType.pluginName  = "Analysis"
config.JobType.psetName    = "step3_me0truth_cfg.py"
config.JobType.pyCfgParams = ["gemStripTruth=1", "oldAnalyzer=1", "recoContent=" + RECO_CONTENT]
config.JobType.inputFiles  = ["step3_RECO_cfg.py"]   # loaded at run time by the pset
config.JobType.outputFiles = ["me0_truth.root"] + (["step3.root"] if RECO_CONTENT == "slim" else [])
config.JobType.numCores         = 4
config.JobType.maxMemoryMB      = 8000
config.JobType.maxJobRuntimeMin = 1200
config.JobType.allowUndistributedCMSSW = True

config.Data.userInputFiles = [l.strip() for l in open(os.path.join(_lists, LIST)) if l.strip()]
config.Data.outputPrimaryDataset = "ME0Truth_" + TAG
config.Data.splitting     = "FileBased"
config.Data.unitsPerJob   = FILES_PER_JOB
config.Data.outLFNDirBase = "/store/user/%s/ME0Truth" % getpass.getuser()
config.Data.publication   = False

# userInputFiles are not in DBS: run where they are stored
config.Site.whitelist   = ["T2_IT_Bari"]
config.Site.storageSite = "T2_IT_Bari"
