%% Main script for Veriton multiresolution vs truncated-FOV comparison
% This script is ready to run from the repository root or from this folder.
% It creates a full-FOV high-resolution OSEM reference, truncated-FOV OSEM,
% and multiresolution OSEM reconstructions with 2x, 4x, and 8x voxels.

clear
clc

suiteDir = fileparts(mfilename("fullpath"));
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
addpath(genpath(fullfile(repoRoot, "source", "m-files")));
addpath(genpath(fullfile(repoRoot, "VeritonCT", "codex-output")));

cfg = mr_compare_config();
cfg.outputDir = fullfile(repoRoot, "MultiResComparisonResults");

% The Veriton options are copied into mr_compare_veriton_options.m.
% To use another Veriton acquisition, edit the fpath/fpathCT defaults there
% or override the factory here.
cfg.optionsFactory = @mr_compare_veriton_options;

% Ground truth and comparison checkpoints.
cfg.groundTruthIterations = 80;
cfg.saveOwnConvergedComparison = true;
cfg.saveFullFovConvergedComparison = true;
cfg.comparisonIterations = [1 2 4 8 16 32];
cfg.includeFullFovConvergence = true;
cfg.multiResolutionVoxelFactors = [2 4 8];
cfg.useSaveNIter = true;

% Main comparison is always against the high-resolution region only.
cfg.saveFullMultiresolutionSlices = false;

% Slice PDF color limits. Leave [] for automatic percentile scaling.
% Example: cfg.sliceClim = [0 700];
% Slice plots use this OSEM iteration for full-FOV, truncated-FOV, and multires.
cfg.slicePlotIteration = 4;
cfg.sliceClim = [];

% High-resolution-region checkpoint volumes are always saved before plotting.
cfg.saveHighResolutionIterationVolumes = true;

% Capture implementation-2 per-iteration timings from verbose output.
cfg.logIterationTiming = true;
cfg.timingLogVerbose = 2;
cfg.saveRawTimingLogs = true;
cfg.plotIterationTiming = true;

results = run_multiresolution_comparison(cfg);
plotFiles = mr_compare_plot_results(results.resultsFile);

disp(results.metrics)
disp(results.reconstructionTiming)
disp(plotFiles)
