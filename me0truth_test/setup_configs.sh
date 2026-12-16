#!/bin/bash
# Make step3_RECO_cfg.py (once, after cmsenv in the CMSSW_20_1_0_pre6 area).
#   setup_configs.sh me0id   HGCAL KF + TICL ME0 muon ID (needs the packages of pre6_port)
#   setup_configs.sh plain   standard pre6 reconstruction
cd "$(dirname "$0")" || exit 1
[ -n "$CMSSW_BASE" ] || { echo "cmsenv first"; exit 1; }
case "$1" in
  me0id) MODS="--procModifiers hgcal_ticl_kf,ticl_me0_muon_id" ;;
  plain) MODS="" ;;
  *) echo "Usage: $0 me0id|plain"; exit 1 ;;
esac
cmsDriver.py step3 -s RAW2DIGI,L1Reco,RECO -n -1 \
  --conditions auto:phase2_realistic_T35 --geometry ExtendedRun4D128 --era Phase2C26I13M9 \
  $MODS --nThreads 4 --no_exec \
  --datatier GEN-SIM-RECO --eventcontent FEVTDEBUGHLT \
  --customise SimGeneral/TruthGraphAssociatorProducers/customiseTruthGraphAssociators.customiseTruthGraphAssociators \
  --filein file:step2.root --fileout file:step3.root --python_filename step3_RECO_cfg.py
