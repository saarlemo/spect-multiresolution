function cfg = mr_compare_config()
%MR_COMPARE_CONFIG Configuration for the multiresolution comparison suite.

cfg.optionsFactory = @mr_compare_veriton_options;

cfg.outputDir = fullfile(pwd, "MultiResComparisonResults");

% Ground truth: conventional full FOV, high-resolution OSEM.
cfg.groundTruthIterations = 80;

% If true, each method is compared to its own cfg.groundTruthIterations
% checkpoint. If false, all methods are compared against the full-FOV
% high-resolution reference.
cfg.compareToOwnConvergedReference = true;

% Checkpoints for naive and multiresolution comparisons.
cfg.comparisonIterations = [1 2 4 8 16 32];

% Also compare the full-FOV high-resolution reconstruction at these
% checkpoints against cfg.groundTruthIterations.
cfg.includeFullFovConvergence = true;

% Multiresolution voxel sizes relative to the high-resolution voxel.
% These map to options.multiResolutionScale = 1 ./ factors.
cfg.multiResolutionVoxelFactors = [2 4 8];

% Metrics are computed inside the original high-resolution FOV only.
cfg.metrics = ["ssim" "rmse" "nrmse" "mae" "psnr" "corr"];

% Slice export settings. Empty sliceIndex means center slice.
% Empty slicePlotIteration uses the largest requested comparison iteration.
cfg.sliceDimension = 3;
cfg.sliceIndex = [];
cfg.slicePlotIteration = [];
cfg.sliceClim = []; % [] = automatic percentile scaling, or [low high].
cfg.saveSlicesForAllIterations = false;

% Use concentration-like values for assembled/full-FOV visualizations.
% The high-resolution comparison region has the same voxel volume in all
% models, so this mainly matters for whole multiresolution visual checks.
cfg.visualizeAsConcentration = true;

% The main comparison uses only the high-resolution part of multiresolution
% reconstructions. Enable this only for diagnostic full-FOV context plots.
cfg.saveFullMultiresolutionSlices = false;

% OMEGA's saveNIter is zero-based. The suite converts the one-based
% cfg.comparisonIterations values when configuring each reconstruction.
cfg.useSaveNIter = true;

% Name prefix for result files.
cfg.experimentName = "multires_vs_naive";

% Optional suite-created cache for the loaded Veriton options. Leave false
% to always reload from the source data paths.
cfg.usePreparedOptionsCache = false;
cfg.preparedOptionsCacheFile = "";

% Save high-resolution-region volumes for every requested checkpoint in a
% separate MAT-file. To save every iteration, set cfg.comparisonIterations
% to the desired full range, e.g. 1:32.
cfg.saveHighResolutionIterationVolumes = true;
cfg.highResolutionIterationVolumeFile = "";

% Implementation 2 reports per-iteration elapsed times when verbose >= 2.
% Timing logs, CSVs, and plots are written only when
% cfg.compareToOwnConvergedReference is true, so every method is timed over
% its own full-convergence run.
cfg.logIterationTiming = true;
cfg.timingLogVerbose = 2;
cfg.saveRawTimingLogs = true;
cfg.timingLogDir = "";
cfg.iterationTimingFile = "";
cfg.reconstructionTimingFile = "";
cfg.plotIterationTiming = true;
cfg.iterationTimingPlotFile = "";
end
