function cfg = mr_compare_config()
%MR_COMPARE_CONFIG Configuration for the multiresolution comparison suite.

cfg.optionsFactory = @mr_compare_veriton_options;

cfg.outputDir = fullfile(pwd, "MultiResComparisonResults");

% Number of iterations to run for each reconstructed comparison method.
cfg.reconstructionIterations = 80;
cfg.groundTruthIterations = cfg.reconstructionIterations; % Legacy alias.

% True reference image for reference metrics such as SSIM/RMSE/NRMSE.
% The MAT variable may be a full-FOV high-resolution volume or only the
% high-resolution ROI. Leave groundTruthVariable empty to auto-detect the
% first numeric array in the MAT file.
cfg.groundTruthFile = "";
cfg.groundTruthVariable = "";
cfg.groundTruthInterpolation = "linear";
cfg.groundTruthFillValue = 0;

% Optional experimental-phantom helper: save the aligned attenuation map so
% it can be edited into an activity ground-truth MAT file.
cfg.saveAttenuationMap = false;
cfg.attenuationMapFile = "";
cfg.stopAfterSavingAttenuationMap = false;

% Checkpoints for truncated-FOV and multiresolution comparisons.
cfg.comparisonIterations = [1 2 4 8 16 32];

% Legacy option retained for old scripts. The suite no longer reconstructs
% a full-FOV converged image as a reference.
cfg.includeFullFovConvergence = false;

% Multiresolution voxel sizes relative to the high-resolution voxel.
% These map to options.multiResolutionScale = 1 ./ factors.
cfg.multiResolutionVoxelFactors = [2 4 8];

% Image metrics are computed inside the original high-resolution FOV only.
% Add "log_likelihood" to compute the Poisson measurement log-likelihood
% from implementation-2 storeFP output. After a run, image/update metrics
% can be changed and recomputed without reconstructing:
%   mr_compare_recompute_metrics(resultsFile, newMetrics)
% This uses the referenced high-resolution checkpoint MAT file. Existing
% log-likelihood values are retained because projections are not saved.
cfg.metrics = ["ssim", "nrmse", "rmse" "mae" "psnr" "corr"];

% Slice export settings. Empty sliceIndex means center slice.
% Empty slicePlotIteration uses the largest requested comparison iteration.
cfg.sliceDimension = 3;
cfg.sliceIndex = [];
cfg.slicePlotIteration = [];
cfg.sliceClim = []; % [] = automatic percentile scaling, or [low high].
cfg.shareSliceColorScale = true;
cfg.sliceFigureSize = [1000 1000]; % Pixel size for saved slice PDFs.
cfg.metricTimingFigureSize = [600 400]; % Size for metric and timing PDFs.
cfg.colormap = "gray";
cfg.showPlotTitles = false;
cfg.useLatexInterpreter = true;
cfg.saveSlicesForAllIterations = false;

% CNR uses a labeled mask from cfg.groundTruthFile. Label 1 is signal,
% label 2 is background, and label 0 is ignored.
cfg.cnrMaskVariable = "";

% Use concentration-like values for assembled/full-FOV visualizations.
% The high-resolution comparison region has the same voxel volume in all
% models, so this mainly matters for whole multiresolution visual checks.
cfg.visualizeAsConcentration = true;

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
