%% Main script for Veriton multiresolution vs truncated-FOV comparison
% This script is ready to run from the repository root or from this folder.
% It creates full-FOV high-resolution OSEM, truncated-FOV OSEM,
% and multiresolution OSEM reconstructions with 2x, 4x, and 8x voxels.

clear
clc

suiteDir = fileparts(mfilename("fullpath"));
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
addpath(genpath(fullfile(repoRoot, "source", "m-files")));
addpath(genpath(fullfile(repoRoot, "VeritonCT", "codex-output")));

cfg = mr_compare_config();
cfg.outputDir = fullfile(repoRoot, "MultiResResults_XCAT_256fov_8i12s");
cfg.experimentName = "XCAT";

% The Veriton options are copied into XCAT_veriton_options.m.
% To use another Veriton acquisition, edit the fpath/fpathCT defaults there
% or override the factory here.
cfg.optionsFactory = @XCAT_veriton_options;

cfg.metrics = ["cnr", "ms_ssim", "log_likelihood"];

% True-reference MAT file for MS-SSIM/RMSE-style metrics. For the experimental
% phantom, set cfg.saveAttenuationMap = true first to save a scanner-grid
% aligned CT template, edit that MAT file into activity values, then use it here.
cfg.groundTruthFile = "MultiResResults_XCAT_256fov/XCAT_attenuation_map.mat";
cfg.groundTruthVariable = "ground_truth";
cfg.saveAttenuationMap = false;
cfg.stopAfterSavingAttenuationMap = false;

% CNR uses a labeled mask from cfg.groundTruthFile. Label 1 is signal,
% label 2 is background, and label 0 is ignored.
cfg.cnrMaskVariable = "CNR_mask";

% Reconstruction and comparison checkpoints.
cfg.reconstructionIterations = 8;
cfg.comparisonIterations = 1:8;
cfg.multiResolutionVoxelFactors = [1 2 4 8];
cfg.useSaveNIter = true;

% Slice PDF color limits. Leave [] for automatic percentile scaling.
% Example: cfg.sliceClim = [0 700];
% Slice plots use this OSEM iteration for full-FOV, truncated, and multires.
cfg.shareSliceColorScale = false;
cfg.slicePlotIteration = 8;
cfg.sliceIndex = 24;
cfg.sliceClim = [0 1000];
cfg.metricTimingFigureSize = [270 405];
cfg.sliceFigureSize = [600 600];

cfg.visualizeAsConcentration = false; 

% High-resolution-region checkpoint volumes are always saved before plotting.
cfg.saveHighResolutionIterationVolumes = true;

% Capture implementation-2 per-iteration timings from verbose output.
cfg.logIterationTiming = true;
cfg.timingLogVerbose = 2;
cfg.saveRawTimingLogs = true;
cfg.plotIterationTiming = true;

results = run_multiresolution_comparison(cfg);
%%
plotResults = results;
plotResults.config.sliceClim = [0 600];
% plotResults.metrics(plotResults.metrics.model == "truncated", :) = [];
plotFiles = mr_compare_plot_results(plotResults);
%%
plotFiles = mr_compare_plot_results(results.resultsFile);

disp(results.metrics)
disp(results.reconstructionTiming)
disp(plotFiles)
