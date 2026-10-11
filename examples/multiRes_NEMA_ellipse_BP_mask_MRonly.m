%% NEMA ellipse-mask multiresolution-only rerun
% This focused rerun deliberately skips the full-FOV and truncated-FOV
% reconstructions. It still calibrates the projector against the saved
% full-FOV ground truth before running the selected multiresolution factors.

clear
clc

exampleDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(exampleDir);
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
setup_multiresolution_comparison();

cfg = mr_compare_config();
outputRoot = string(getenv("OMEGA_NEMA_MASK_RESULTS_DIR"));
if strlength(outputRoot) == 0
    outputRoot = fullfile(fileparts(repoRoot), ...
        "MultiResResults_NEMA_240430_type2_ellipse_BP_mask_MRonly");
end
cfg.outputDir = char(outputRoot);
cfg.experimentName = "NEMA_240430_type2_ellipse_BP_mask_MRonly";
cfg.optionsFactory = @NEMA_veriton_options;

dataRoot = string(getenv("OMEGA_TOMODATA_ROOT"));
if strlength(dataRoot) == 0
    error("multiRes_NEMA_ellipse_BP_mask_MRonly:MissingDataRoot", ...
        "Set OMEGA_TOMODATA_ROOT to the tomodata directory before running this example.");
end
cfg.groundTruthFile = fullfile(dataRoot, "Veriton", ...
    "240430_Patient_20240430", "NEMA_attenuation_map.mat");
cfg.groundTruthVariable = "ground_truth";
cfg.cnrMaskVariable = "CNR_mask";
cfg.saveAttenuationMap = false;
cfg.stopAfterSavingAttenuationMap = false;

cfg.metrics = ["cnr", "signal_cv", "ms_ssim", "slice_ms_ssim", "log_likelihood"];
cfg.reconstructionIterations = 8;
cfg.comparisonIterations = 1:8;
cfg.multiResolutionVoxelFactors = [2 4 8];
cfg.multiResolutionOnly = true;
cfg.sliceDimension = 3;
cfg.sliceIndex = 12;
cfg.slicePlotIteration = 8;
cfg.sliceClim = [0 100];
cfg.shareSliceColorScale = false;
cfg.logIterationTiming = true;
cfg.timingLogVerbose = 2;
cfg.saveRawTimingLogs = true;
cfg.plotIterationTiming = true;

results = run_multiresolution_comparison(cfg);
plotFiles = mr_compare_plot_results(results);

disp(results.reconstructionTiming)
disp(plotFiles)
