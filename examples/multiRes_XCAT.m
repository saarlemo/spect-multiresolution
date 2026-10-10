%% Main script for Veriton multiresolution vs truncated-FOV comparison
% This script resolves paths from its own location and can run from any cwd.
% It creates full-FOV high-resolution OSEM, truncated-FOV OSEM,
% and multiresolution OSEM reconstructions with 2x, 4x, and 8x voxels.

clear
clc

exampleDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(exampleDir);
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
setup_multiresolution_comparison();

cfg = mr_compare_config();
cfg.outputDir = fullfile(repoRoot, "MultiResResults_XCAT_256fov_8i12s");
cfg.experimentName = "XCAT";

% The Veriton options are copied into XCAT_veriton_options.m.
% To use another Veriton acquisition, edit the fpath/fpathCT defaults there
% or override the factory here.
cfg.optionsFactory = @XCAT_veriton_options;

cfg.metrics = ["cnr", "signal_cv", "ms_ssim", "slice_ms_ssim", "log_likelihood"];

% Mandatory full-FOV ground truth in kBq/mL. It calibrates the projector
% before reconstruction and is also used for MS-SSIM/RMSE-style metrics.
cfg.groundTruthFile = fullfile(cfg.outputDir, "XCAT_attenuation_map.mat");
cfg.groundTruthVariable = "ground_truth";
cfg.saveAttenuationMap = false;
cfg.stopAfterSavingAttenuationMap = false;

% CNR and signal CV use a labeled mask from cfg.groundTruthFile. Label 1 is
% signal, label 2 is background, and label 0 is ignored.
cfg.cnrMaskVariable = "CNR_mask";

% Reconstruction and comparison checkpoints.
cfg.reconstructionIterations = 8;
cfg.comparisonIterations = 1:8;
cfg.multiResolutionVoxelFactors = [1 2 4 8];

% Slice PDF color limits. Leave [] for automatic percentile scaling.
% Example: cfg.sliceClim = [0 700];
% Slice plots use this OSEM iteration for full-FOV, truncated, and multires.
cfg.shareSliceColorScale = false;
cfg.slicePlotIteration = 8;
cfg.sliceIndex = 24;
cfg.sliceClim = [0 1000];
cfg.metricTimingFigureSize = [270 405];
cfg.sliceFigureSize = [600 600];

% Capture implementation-2 per-iteration timings from verbose output.
cfg.logIterationTiming = true;
cfg.timingLogVerbose = 2;
cfg.saveRawTimingLogs = true;
cfg.plotIterationTiming = true;

results = run_multiresolution_comparison(cfg);
%%
plotResults = mr_compare_recompute_metrics(results.resultsFile, ...
    ["cnr", "signal_cv", "ms_ssim", "log_likelihood"]);
plotResults.config.sliceClim = [0 600];
plotFiles = mr_compare_plot_results(plotResults);

%%
plotFiles = mr_compare_plot_results(results.resultsFile);

disp(results.metrics)
disp(results.reconstructionTiming)
disp(plotFiles)
