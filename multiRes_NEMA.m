%% Main script for Veriton multiresolution vs naive truncation comparison
% This script is ready to run from the repository root or from this folder.
% It creates a full-FOV high-resolution OSEM reference, naive truncated OSEM,
% and multiresolution OSEM reconstructions with 2x, 4x, and 8x voxels.

clear
clc

suiteDir = fileparts(mfilename("fullpath"));
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
addpath(genpath(fullfile(repoRoot, "source", "m-files")));
addpath(genpath(fullfile(repoRoot, "VeritonCT", "codex-output")));

cfg = mr_compare_config();
cfg.outputDir = fullfile(repoRoot, "MultiResResults_NEMA");
cfg.experimentName = "NEMA";

% The Veriton options are copied into NEMA_veriton_options.m.
% To use another Veriton acquisition, edit the fpath/fpathCT defaults there
% or override the factory here.
cfg.optionsFactory = @NEMA_veriton_options;

cfg.metrics = ["ssim", "update_norm"];

% True-reference MAT file for SSIM/RMSE-style metrics. For the experimental
% phantom, set cfg.saveAttenuationMap = true first to save a scanner-grid
% aligned CT template, edit that MAT file into activity values, then use it here.
cfg.groundTruthFile = "";
cfg.groundTruthVariable = "";
cfg.saveAttenuationMap = false;
cfg.stopAfterSavingAttenuationMap = false;

% Reconstruction and comparison checkpoints.
cfg.reconstructionIterations = 16; %256;
cfg.comparisonIterations = [1 2 3 4 6 8 12 16];% 24 32 48 64 96 128 192 256];
cfg.multiResolutionVoxelFactors = [1 2 4 8];
cfg.useSaveNIter = true;

% Main comparison is always against the high-resolution region only.
cfg.saveFullMultiresolutionSlices = false;

% Slice PDF color limits. Leave [] for automatic percentile scaling.
% Example: cfg.sliceClim = [0 700];
% Slice plots use this OSEM iteration for full-FOV, naive, and multires.
cfg.slicePlotIteration = 4;
cfg.sliceIndex = 12;
cfg.sliceClim = [];

% High-resolution-region checkpoint volumes are always saved before plotting.
cfg.saveHighResolutionIterationVolumes = true;

% Capture implementation-2 per-iteration timings from verbose output.
cfg.logIterationTiming = true;
cfg.timingLogVerbose = 2;
cfg.saveRawTimingLogs = true;
cfg.plotIterationTiming = true;

results = run_multiresolution_comparison(cfg);
%%
plotFiles = mr_compare_plot_results(results.resultsFile);

disp(results.metrics)
disp(results.reconstructionTiming)
disp(plotFiles)
