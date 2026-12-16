import FWCore.ParameterSet.Config as cms

from RecoTICL.Configuration.FastJetStep_cff import *
from RecoTICL.Configuration.CLUE3DHighStep_cff import *
from RecoTICL.Configuration.MIPStep_cff import *
from RecoTICL.Configuration.TrkEMStep_cff import *
from RecoTICL.Configuration.TrkStep_cff import *
from RecoTICL.Configuration.EMStep_cff import *
from RecoTICL.Configuration.HADStep_cff import *
from RecoTICL.Configuration.CLUE3DEM_cff import *
from RecoTICL.Configuration.CLUE3DHAD_cff import *
from RecoTICL.Configuration.PRbyRecovery_cff import *
from RecoTICL.Configuration.CLUE3DBarrel_cff import *
from RecoTICL.Configuration.KalmanFilterStep_cff import *

from RecoTICL.LayerClustering.ticlLayerTileProducer_cfi import ticlLayerTileProducer
from RecoTICL.ParticleFlow.pfTICLProducer_cfi import pfTICLProducer as _pfTICLProducer

from RecoTICL.Linking.tracksterLinksProducer_cfi import tracksterLinksProducer as _tracksterLinksProducer
from RecoTICL.Interpretation.ticlCandidateProducer_cfi import ticlCandidateProducer as _ticlCandidateProducer
from RecoTICL.Superclustering.superclustering_cff import *

from RecoTICL.Interpretation.mtdSoAProducer_cfi import mtdSoAProducer as _mtdSoAProducer
# the ONNX Runtime based inference and linking algorithms require the ONNXService
from PhysicsTools.ONNXRuntime.ONNXService_cfi import ONNXService
from Configuration.ProcessModifiers.ticlv5_TrackLinkingGNN_cff import ticlv5_TrackLinkingGNN

from Configuration.ProcessModifiers.ticl_superclustering_mustache_ticl_cff import ticl_superclustering_mustache_ticl
from Configuration.ProcessModifiers.ticl_barrel_cff import ticl_barrel

ticlLayerTileTask = cms.Task(ticlLayerTileProducer)


# TICLv5 is now the default configuration
ticlTracksterLinks = _tracksterLinksProducer.clone(
    tracksters_collections = cms.VInputTag(
        'ticlTrackstersCLUE3DHigh',
        'ticlTrackstersRecovery'
    ),
    linkingPSet = cms.PSet(
      cylinder_radius_sqr_split = cms.float(9),
      proj_distance_split = cms.float(5),
      track_time_quality_threshold = cms.float(0.5),
      min_num_lcs = cms.uint32(15),
      min_trackster_energy = cms.float(20),
      pca_quality_th = cms.float(0.85),
      dot_prod_th = cms.float(0.97),
      lower_boundary = cms.vfloat(20, 10),  
      upper_boundary = cms.vfloat(150, 100),  
      upper_distance_projective_sqr = cms.vfloat(4, 60),  
      lower_distance_projective_sqr = cms.vfloat(4, 60),  
      min_distance_z = cms.vfloat(35, 35),  
      upper_distance_projective_sqr_closest_points = cms.vfloat(5, 30),  
      lower_distance_projective_sqr_closest_points = cms.vfloat(10, 50),  
      max_z_distance_closest_points = cms.vfloat(35, 35),
      cylinder_radius_sqr = cms.vfloat(9, 15),  
      deltaRxy = cms.float(4.),
      algo_verbosity = cms.int32(0),
      type = cms.string('Skeletons')
    ),  
    regressionAndPid = cms.bool(False),
    inferenceAlgo = cms.string(''),
    pluginInferenceAlgoTracksterInferenceByDNN = cms.PSet(
        algo_verbosity = cms.int32(0),
        doPID = cms.int32(1),
        doRegression = cms.int32(1),
        inputNames  = cms.vstring('input'),
        output_en   = cms.vstring('enreg_output'),
        output_id   = cms.vstring('pid_output'),
        eid_min_cluster_energy = cms.float(1),
        eid_n_clusters = cms.int32(10),
        eid_n_layers = cms.int32(50),
        onnxEnergyModelPath = cms.string('RecoHGCal/TICL/data/ticlv5/onnx_models/DNN/linking/energy_v0.onnx'),
        onnxPIDModelPath = cms.string('RecoHGCal/TICL/data/ticlv5/onnx_models/DNN/linking/id_v0.onnx'),
        type = cms.string('TracksterInferenceByDNN')
    ),
    pluginInferenceAlgoTracksterInferenceByPFN = cms.PSet(
        algo_verbosity = cms.int32(0),
        doPID = cms.int32(1),
        doRegression = cms.int32(1),
        inputNames  = cms.vstring('input','input_tr_features'),
        output_en   = cms.vstring('enreg_output'),
        output_id   = cms.vstring('pid_output'),
        eid_min_cluster_energy = cms.float(2.5),
        eid_n_clusters = cms.int32(10),
        eid_n_layers = cms.int32(50),
        onnxEnergyModelPath = cms.string('RecoHGCal/TICL/data/ticlv5/onnx_models/PFN/linking/energy_v1.onnx'),
        onnxPIDModelPath = cms.string('RecoHGCal/TICL/data/ticlv5/onnx_models/CNN/linking/id_v0.onnx'),
        type = cms.string('TracksterInferenceByPFN')
    )
)

ticlCandidate = _ticlCandidateProducer.clone(
    inferenceAlgo=cms.string('TracksterInferenceByPFN'),
    regressionAndPid = cms.bool(True),
    pluginInferenceAlgoTracksterInferenceByPFN=cms.PSet(
        algo_verbosity=cms.int32(0),
        onnxPIDModelPath=cms.string('RecoHGCal/TICL/data/ticlv5/onnx_models/CNN/linking/id_v0.onnx'),
        onnxEnergyModelPath=cms.string('RecoHGCal/TICL/data/ticlv5/onnx_models/PFN/linking/energy_v1.onnx'),
        inputNames=cms.vstring('input', 'input_tr_features'),
        output_en=cms.vstring('enreg_output'),
        output_id=cms.vstring('pid_output'),
        eid_min_cluster_energy=cms.float(2.5),
        eid_n_layers=cms.int32(50),
        eid_n_clusters=cms.int32(10),
        doPID=cms.int32(1),
        doRegression=cms.int32(1),
        type=cms.string('TracksterInferenceByPFN')
    )
)

ticlv5_TrackLinkingGNN.toModify(ticlCandidate,
        interpretationDescPSet = cms.PSet(
            onnxTrkLinkingModelFirstDisk = cms.FileInPath('RecoHGCal/TICL/data/ticlv5/onnx_models/TrackLinking_GNN/FirstDiskPropGNN_v0.onnx'),
            onnxTrkLinkingModelInterfaceDisk = cms.FileInPath('RecoHGCal/TICL/data/ticlv5/onnx_models/TrackLinking_GNN/InterfaceDiskPropGNN_v0.onnx'),
            inputNames = cms.vstring('x', 'edge_index', 'edge_attr'),
            output = cms.vstring('output'),
            delta_tk_ts = cms.float(0.1),
            thr_gnn = cms.float(0.5),
            type = cms.string('GNNLink')
        )
    )
mtdSoA = _mtdSoAProducer.clone()

# pfTICL uses ticlCandidate by default in v5
pfTICL = _pfTICLProducer.clone(
    ticlCandidateSrc = cms.InputTag('ticlCandidate')
)



ticlPFTask = cms.Task(pfTICL)

# v5 iterations: CLUE3DHigh + Recovery
ticlIterationsTask = cms.Task(
    ticlCLUE3DHighStepTask,
    ticlRecoveryStepTask
)

ticlIterLabelsPSet = cms.PSet(
    labels=cms.vstring(
        "ticlTrackstersCLUE3DHigh",
        "ticlTracksterLinks",
        "ticlCandidate",
        "ticlTracksterLinksSuperclusteringDNN"
    )
)

ticl_superclustering_mustache_ticl.toModify(
    ticlIterLabelsPSet,
    labels=cms.vstring(
        "ticlTrackstersCLUE3DHigh",
        "ticlTracksterLinks",
        "ticlCandidate",
        "ticlTracksterLinksSuperclusteringMustache"
    )
)

associatorsInstances = []
for labelts in ticlIterLabelsPSet.labels:
    for labelsts in ["ticlSimTracksters", "ticlSimTrackstersfromCPs"]:
        associatorsInstances.append(labelts + "To" + labelsts)
        associatorsInstances.append(labelsts + "To" + labelts)

ticlTracksterLinksTask = cms.Task(ticlTracksterLinks, ticlSuperclusteringTask)

# mergeTICLTask default for v5
mergeTICLTask = cms.Task(
    ticlLayerTileTask,
    ticlIterationsTask,
    ticlTracksterLinksTask
)


mtdSoATask = cms.Task(mtdSoA)
ticlCandidateTask = cms.Task(ticlCandidate)



# iterTICLTask default for v5
iterTICLTask = cms.Task(
    mergeTICLTask,
    mtdSoATask, 
    ticlCandidateTask,
    ticlPFTask
)


# HFNose remains on legacy iterations
ticlLayerTileHFNose = ticlLayerTileProducer.clone(
    detector = 'HFNose'
)

# Add Kalman Filter
from Configuration.ProcessModifiers.hgcal_ticl_kf_cff import hgcal_ticl_kf
ticlRecHitTile = ticlLayerTileProducer.clone(
    isLC = False
)

ticlRecHitTileTask = cms.Task(ticlRecHitTile)
hgcal_ticl_kf.toModify(ticlIterationsTask, func=lambda x : x.add(ticlRecHitTileTask, ticlKalmanFilterStepTask))

# ME0 muon ID (tracker muon + ME0 segment, |eta| >= 2.3) in the TICL muon interpretation:
# Loose = KF track with >= 40 valid HGCAL hits, Medium/Tight = Loose + BDT. Needs the KF.
from Configuration.ProcessModifiers.ticl_me0_muon_id_cff import ticl_me0_muon_id
(hgcal_ticl_kf & ticl_me0_muon_id).toModify(ticlCandidate,
    muonInterpretationDescPSet = dict(onnx_model_path = "RecoTICL/Interpretation/data/ME0MuonID/me0_bdt_v1.onnx"),
    # a muon track rejected by the ID and with no trackster must still become a TICL
    # (charged-hadron) candidate: the standard PF vetoes only the pfTICL tracks, and would
    # otherwise rebuild it as a PF muon with PFMuonAlgo
    rejectedMuonsAsChargedHadrons = True
)

ticlLayerTileHFNoseTask = cms.Task(ticlLayerTileHFNose)
iterHFNoseTICLTask = cms.Task(
    ticlLayerTileHFNoseTask,
    ticlHFNoseTrkEMStepTask,
    ticlHFNoseEMStepTask,
    ticlHFNoseTrkStepTask,
    ticlHFNoseHADStepTask,
    ticlHFNoseMIPStepTask
)

ticlLayerTileBarrel = ticlLayerTileProducer.clone(
    detector = 'Barrel',
)

ticlLayerTileBarrelTask = cms.Task(filteredLayerClustersCLUE3DBarrel
    ,ticlLayerTileBarrel)

iterBarrelTICLTask = cms.Task(ticlLayerTileBarrel
    ,ticlCLUE3DBarrelTask
)

ticl_barrel.toModify(mergeTICLTask, func=lambda x : x.add(ticlLayerTileBarrelTask, iterBarrelTICLTask))

