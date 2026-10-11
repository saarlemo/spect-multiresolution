function cfg = mr_compare_config()
%MR_COMPARE_CONFIG Configuration for the multiresolution comparison suite.

cfg.optionsFactory = @mr_compare_veriton_options;

suiteDir = fileparts(mfilename("fullpath"));
repoRoot = fileparts(suiteDir);
cfg.outputDir = fullfile(repoRoot, "MultiResComparisonResults");

% Number of iterations to run for each reconstructed comparison method.
cfg.reconstructionIterations = 80;

% Mandatory full-FOV activity-concentration reference in kBq/mL. Before
% reconstruction, its forward projection is used to estimate one global
% OMEGA correction factor. The same calibrated operator is then used for
% every method. Leave groundTruthVariable empty to auto-detect the first
% numeric array in the MAT file.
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

% Multiresolution voxel sizes relative to the high-resolution voxel.
% These map to options.multiResolutionScale = 1 ./ factors.
cfg.multiResolutionVoxelFactors = [2 4 8];

% When true, run only the factors above. The suite still loads the Veriton
% inputs, prepares the ground-truth reference, and calibrates the projector,
% but skips the full-FOV and truncated-FOV reconstructions.
cfg.multiResolutionOnly = false;

% Image metrics are computed inside the original high-resolution FOV only.
% Reconstructions and reference metrics are reported in kBq/mL. The suite
% never rescales individual reconstruction methods.
% "slice_ms_ssim" computes one 2-D multiscale SSIM value per slice at every
% cfg.comparisonIterations checkpoint using cfg.sliceMetricDimension.
% Add "log_likelihood" to compute the full-data Poisson log-likelihood at
% each saved checkpoint. Every measurement subset is forward-projected from
% that same saved image. After a run, image/update metrics can be changed and
% recomputed without reconstructing; saved full-data likelihood scalars are
% reused when log_likelihood was enabled during reconstruction:
%   mr_compare_recompute_metrics(resultsFile, newMetrics)
% The older mixed-state subset projections are not used for this metric.
cfg.metrics = ["ms_ssim", "slice_ms_ssim", "nrmse", "rmse" "mae" "psnr" "corr"];
cfg.sliceMetricDimension = 3;

% Slice export settings. Empty sliceIndex means center slice.
% Slice plots default to iteration 4.
cfg.sliceDimension = 3;
cfg.sliceIndex = [];
cfg.slicePlotIteration = 4;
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

% Name prefix for result files.
cfg.experimentName = "multires_vs_truncated";

% Optional suite-created cache for the loaded Veriton options. Leave false
% to always reload from the source data paths.
cfg.usePreparedOptionsCache = false;
cfg.preparedOptionsCacheFile = "";

% High-resolution-region checkpoint volumes are saved for metric recomputation
% and animations. To save every iteration, set cfg.comparisonIterations to
% the desired full range, e.g. 1:32.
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
