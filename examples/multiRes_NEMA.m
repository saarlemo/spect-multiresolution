%% Main script for Veriton multiresolution vs truncated-FOV comparison
% This script resolves paths from its own location and can run from any cwd.
% It creates full-FOV high-resolution OSEM, truncated-FOV OSEM,
% and multiresolution OSEM reconstructions with 1x, 2x, 4x, and 8x voxels.

clear
clc

exampleDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(exampleDir);
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
setup_multiresolution_comparison();

cfg = mr_compare_config();
defaultOutputDir = fullfile(repoRoot, "MultiResResults_NEMA_256fov_8i12s_normalized");
outputDirOverride = string(getenv("OMEGA_NEMA_RESULTS_DIR"));
if strlength(outputDirOverride) > 0
    cfg.outputDir = char(outputDirOverride);
else
    cfg.outputDir = defaultOutputDir;
end
cfg.experimentName = "NEMA";

% The Veriton options are copied into NEMA_veriton_options.m.
% To use another Veriton acquisition, edit the fpath/fpathCT defaults there
% or override the factory here.
cfg.optionsFactory = @NEMA_veriton_options;

cfg.metrics = ["cnr", "signal_cv", "ms_ssim", "slice_ms_ssim", "log_likelihood"];

% Mandatory full-FOV ground truth in kBq/mL. It calibrates the projector
% before reconstruction and is also used for MS-SSIM/RMSE-style metrics.
% To create its scanner-grid template, set cfg.saveAttenuationMap = true and
% cfg.stopAfterSavingAttenuationMap = true, then edit the saved MAT file.
groundTruthOverride = string(getenv("OMEGA_NEMA_GROUND_TRUTH_FILE"));
if strlength(groundTruthOverride) > 0
    cfg.groundTruthFile = char(groundTruthOverride);
else
    cfg.groundTruthFile = fullfile(cfg.outputDir, "NEMA_attenuation_map.mat");
end
cfg.groundTruthVariable = "ground_truth";
cfg.saveAttenuationMap = false;
cfg.stopAfterSavingAttenuationMap = false;

% CNR and signal CV use a labeled mask from cfg.groundTruthFile. Label 1 is
% signal, label 2 is background, and label 0 is ignored.
cfg.cnrMaskVariable = "CNR_mask";

% Reconstruction and comparison checkpoints.
cfg.reconstructionIterations = 8;
cfg.comparisonIterations = [1 2 3 4 5 6 7 8];
cfg.multiResolutionVoxelFactors = [1 2 4 8];

% Slice PDF color limits. Leave [] for automatic percentile scaling.
% Example: cfg.sliceClim = [0 700];
% Slice plots use this OSEM iteration for full-FOV, truncated, and multires.
cfg.shareSliceColorScale = false;
cfg.slicePlotIteration = 4;
cfg.sliceIndex = 12;
cfg.sliceClim = [0 100];
cfg.metricTimingFigureSize = [270 405];
cfg.sliceFigureSize = [600 600];

% Capture implementation-2 per-iteration timings from verbose output.
cfg.logIterationTiming = true;
cfg.timingLogVerbose = 2;
cfg.saveRawTimingLogs = true;
cfg.plotIterationTiming = true;

results = run_multiresolution_comparison(cfg);
%%
plotFiles = mr_compare_plot_results(results);
%%

% plotFiles = mr_compare_plot_results(results.resultsFile);

disp(results.metrics)
disp(results.reconstructionTiming)
disp(plotFiles)
