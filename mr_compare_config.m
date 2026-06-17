function cfg = mr_compare_config()
%MR_COMPARE_CONFIG Configuration for the multiresolution comparison suite.

cfg.optionsFactory = @mr_compare_veriton_options;

cfg.outputDir = fullfile(pwd, "MultiResComparisonResults");

% Ground truth: conventional full FOV, high-resolution OSEM.
cfg.groundTruthIterations = 80;

% Enabled reference comparisons. Every method is reconstructed to
% cfg.groundTruthIterations; these flags only control reference comparisons
% saved and plotted from the saved checkpoints.
cfg.saveOwnConvergedComparison = true;
cfg.saveFullFovConvergedComparison = true;

% Checkpoints for truncated-FOV and multiresolution comparisons.
cfg.comparisonIterations = [1 2 4 8 16 32];

% Also compare the full-FOV high-resolution reconstruction at these
% checkpoints against cfg.groundTruthIterations.
cfg.includeFullFovConvergence = true;

% Multiresolution voxel sizes relative to the high-resolution voxel.
% These map to options.multiResolutionScale = 1 ./ factors.
cfg.multiResolutionVoxelFactors = [2 4 8];

% Metrics are computed inside the original high-resolution FOV only.
cfg.metrics = ["ssim", "nrmse", "rmse" "mae" "psnr" "corr"];

% Slice export settings. Empty sliceIndex means center slice.
% Empty slicePlotIteration uses the largest requested comparison iteration.
cfg.sliceDimension = 3;
cfg.sliceIndex = [];
cfg.slicePlotIteration = [];
cfg.sliceClim = []; % [] = automatic percentile scaling, or [low high].
cfg.shareSliceColorScale = true;
cfg.colormap = "gray";
cfg.showPlotTitles = false;
cfg.useLatexInterpreter = true;
cfg.saveSlicesForAllIterations = false;

% CNR is evaluated on the full FOV. Explicit full-FOV signal/background
% masks take precedence; otherwise cfg.cnrMask or an auto-derived maskBP is
% used as signal, with its complement used as background.
cfg.cnrSignalMask = [];
cfg.cnrBackgroundMask = [];
cfg.cnrMask = [];
cfg.cnrUseMaskBP = true;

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
cfg.experimentName = "multires_vs_truncated";

% Optional suite-created cache for the loaded Veriton options. Leave false
% to always reload from the source data paths.
cfg.usePreparedOptionsCache = false;
cfg.preparedOptionsCacheFile = "";

% High-resolution-region checkpoint volumes are always saved in a separate
% MAT-file before plotting. To save every iteration, set
% cfg.comparisonIterations to the desired full range, e.g. 1:32.
cfg.saveHighResolutionIterationVolumes = true;
cfg.highResolutionIterationVolumeFile = "";

% Implementation 2 reports per-iteration elapsed times when verbose >= 2.
cfg.logIterationTiming = true;
cfg.timingLogVerbose = 2;
cfg.saveRawTimingLogs = true;
cfg.timingLogDir = "";
cfg.iterationTimingFile = "";
cfg.reconstructionTimingFile = "";
cfg.plotIterationTiming = true;
cfg.iterationTimingPlotFile = "";
end
