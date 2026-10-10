function tests = test_mr_compare_recompute_metrics
suiteDir = fileparts(fileparts(mfilename("fullpath")));
addpath(suiteDir);
setup_multiresolution_comparison();
tests = functiontests(localfunctions);
end

function testProjectionMetricsRequireStoredForwardProjections(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

resultsFile = fullfile(outputDir, "synthetic_results.mat");
iterationVolumeFile = fullfile(outputDir, "synthetic_highres_iterations.mat");

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "synthetic";
cfg.reconstructionIterations = 2;
cfg.comparisonIterations = [1 2];
cfg.slicePlotIteration = 2;
cfg.multiResolutionVoxelFactors = 2;
cfg.metrics = ["rmse" "update_rmse" "log_likelihood"];

iterationVolumes = struct();
iterationVolumes.full_fov = synthetic_case(2);
iterationVolumes.truncated = synthetic_case(3);
iterationVolumes.multires_2x = synthetic_case(4);
save(iterationVolumeFile, "iterationVolumes", "-v7.3");

results = struct();
results.config = cfg;
results.groundTruth = struct( ...
    "enabled", true, ...
    "highResolutionVolume", ones(2, 2, 2, "single"));
results.cnr = struct("metricConfig", struct());
results.iterationVolumeFile = iterationVolumeFile;
results.resultsFile = resultsFile;
results.metrics = synthetic_projection_metrics();
save(resultsFile, "results", "-v7.3");

verifyError(testCase, @() mr_compare_recompute_metrics(resultsFile), ...
    "mr_compare:ProjectionMetricsUnavailable");
end

function testMetricArgumentReplacesSavedMetricSelection(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

resultsFile = fullfile(outputDir, "synthetic_results.mat");
iterationVolumeFile = fullfile(outputDir, "synthetic_highres_iterations.mat");

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "synthetic";
cfg.reconstructionIterations = 2;
cfg.comparisonIterations = [1 2];
cfg.slicePlotIteration = 2;
cfg.multiResolutionVoxelFactors = 2;
cfg.metrics = "rmse";

iterationVolumes = struct();
iterationVolumes.full_fov = synthetic_case(2);
iterationVolumes.truncated = synthetic_case(3);
iterationVolumes.multires_2x = synthetic_case(4);
save(iterationVolumeFile, "iterationVolumes", "-v7.3");

results = struct();
results.config = cfg;
results.groundTruth = struct( ...
    "enabled", true, ...
    "highResolutionVolume", ones(2, 2, 2, "single"));
results.cnr = struct("metricConfig", struct());
results.iterationVolumeFile = iterationVolumeFile;
results.resultsFile = resultsFile;
results.metricsFile = "";
results.metrics = table();
save(resultsFile, "results", "-v7.3");

actual = mr_compare_recompute_metrics(resultsFile, ["mae" "nrmse"]);

verifyEqual(testCase, actual.config.metrics, ["mae" "nrmse"]);
verifyEqual(testCase, height(actual.metrics), 6);
verifyTrue(testCase, ismember("mae", string(actual.metrics.Properties.VariableNames)));
verifyTrue(testCase, ismember("nrmse", string(actual.metrics.Properties.VariableNames)));
verifyFalse(testCase, ismember("rmse", string(actual.metrics.Properties.VariableNames)));
end

function testMsSsimUsesOnlyTrueGroundTruthReference(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

resultsFile = fullfile(outputDir, "synthetic_results.mat");
iterationVolumeFile = fullfile(outputDir, "synthetic_highres_iterations.mat");

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "synthetic";
cfg.reconstructionIterations = 2;
cfg.comparisonIterations = [1 2];
cfg.slicePlotIteration = 2;
cfg.multiResolutionVoxelFactors = 2;
cfg.metrics = "ms_ssim";

iterationVolumes = struct();
iterationVolumes.full_fov = synthetic_constant_case();
iterationVolumes.truncated = synthetic_constant_case();
iterationVolumes.multires_2x = synthetic_constant_case();
save(iterationVolumeFile, "iterationVolumes", "-v7.3");

results = struct();
results.config = cfg;
results.groundTruth = struct( ...
    "enabled", true, ...
    "highResolutionVolume", ones(32, 32, 32, "single"));
results.cnr = struct("metricConfig", struct());
results.iterationVolumeFile = iterationVolumeFile;
results.resultsFile = resultsFile;
results.metricsFile = "";
results.metrics = table();
save(resultsFile, "results", "-v7.3");

actual = mr_compare_recompute_metrics(resultsFile);

verifyEqual(testCase, height(actual.metrics), 6);
verifyEqual(testCase, unique(actual.metrics.referenceType), "true_ground_truth");
verifyEqual(testCase, actual.metrics.ms_ssim, ones(6, 1));
end

function testLogLikelihoodIsRecomputedFromSavedForwardProjections(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

resultsFile = fullfile(outputDir, "synthetic_results.mat");
iterationVolumeFile = fullfile(outputDir, "synthetic_highres_iterations.mat");

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "synthetic";
cfg.reconstructionIterations = 2;
cfg.comparisonIterations = [1 2];
cfg.slicePlotIteration = 2;
cfg.multiResolutionVoxelFactors = 2;
cfg.metrics = "log_likelihood";

iterationVolumes = struct();
iterationVolumes.full_fov = synthetic_case(2);
iterationVolumes.truncated = synthetic_case(2);
iterationVolumes.multires_2x = synthetic_case(2);
forwardProjections = struct();
forwardProjections.full_fov = synthetic_projection_data();
forwardProjections.truncated = synthetic_projection_data();
forwardProjections.multires_2x = synthetic_projection_data();
save(iterationVolumeFile, "iterationVolumes", "forwardProjections", "-v7.3");

projectionOptions = synthetic_projection_options();
results = struct();
results.config = cfg;
results.groundTruth = struct( ...
    "enabled", false, ...
    "highResolutionVolume", []);
results.cnr = struct("metricConfig", struct());
results.full_fov.options = projectionOptions;
results.truncated.options = projectionOptions;
results.multires_2x.options = projectionOptions;
results.iterationVolumeFile = iterationVolumeFile;
results.resultsFile = resultsFile;
results.metricsFile = "";
results.metrics = synthetic_projection_metrics();
results.metrics.log_likelihood(:) = -999;
save(resultsFile, "results", "-v7.3");

actual = mr_compare_recompute_metrics(resultsFile);

firstIteration = 3 * log(2) - 3;
secondIteration = 2 * log(2) + 3 * log(3) - 5;
expected = repmat([firstIteration; secondIteration], 3, 1);
verifyEqual(testCase, actual.metrics.referenceType, repmat("measurements", 6, 1));
verifyEqual(testCase, actual.metrics.log_likelihood, expected, "AbsTol", 1e-12);
end

function testMsSsimMatchesDirectReferenceFirstMatlabCall(testCase)
rng(42);
reference = rand(32, 32, 32, "single");
estimate = reference;
estimate(9:24, 9:24, 9:24) = estimate(9:24, 9:24, 9:24) * 0.8;

expected = double(multissim3(reference, estimate));
actual = mr_compare_ms_ssim(reference, estimate);

verifyEqual(testCase, actual, expected, "AbsTol", 1e-12);
verifyEqual(testCase, actual, double(multissim3(estimate, reference)), "AbsTol", 1e-12);
end

function testSliceMsSsimProducesOneValuePerThirdDimensionSlice(testCase)
rng(7);
reference = rand(32, 32, 24, "single");
estimate = reference;
estimate(:, :, 7) = estimate(:, :, 7) * 0.6;

records = mr_compare_slice_ms_ssim( ...
    reference, estimate, "full_fov", 4, NaN, 3);
metrics = mr_compare_metric_records_to_table(records);

verifyEqual(testCase, height(metrics), 24);
verifyEqual(testCase, metrics.sliceDimension, repmat(3, 24, 1));
verifyEqual(testCase, metrics.sliceIndex, (1:24)');
verifyEqual(testCase, metrics.iteration, repmat(4, 24, 1));
verifyLessThan(testCase, metrics.slice_ms_ssim(7), 1);
unchangedSlices = setdiff(1:24, 7);
verifyEqual(testCase, metrics.slice_ms_ssim(unchangedSlices), ...
    ones(23, 1), "AbsTol", 1e-12);
end

function testSliceMsSsimIsRecomputedFromSavedVolumes(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

resultsFile = fullfile(outputDir, "synthetic_results.mat");
iterationVolumeFile = fullfile(outputDir, "synthetic_highres_iterations.mat");

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "synthetic";
cfg.reconstructionIterations = 2;
cfg.comparisonIterations = [1 2];
cfg.slicePlotIteration = 2;
cfg.multiResolutionVoxelFactors = 2;
cfg.metrics = "slice_ms_ssim";
cfg.sliceMetricDimension = 3;

iterationVolumes = struct();
iterationVolumes.full_fov = synthetic_slice_case();
iterationVolumes.truncated = synthetic_slice_case();
iterationVolumes.multires_2x = synthetic_slice_case();
save(iterationVolumeFile, "iterationVolumes", "-v7.3");

results = struct();
results.config = cfg;
results.groundTruth = struct( ...
    "enabled", true, ...
    "highResolutionVolume", ones(32, 32, 3, "single"));
results.cnr = struct("metricConfig", struct());
results.iterationVolumeFile = iterationVolumeFile;
results.resultsFile = resultsFile;
results.metricsFile = "";
results.metrics = table();
save(resultsFile, "results", "-v7.3");

actual = mr_compare_recompute_metrics(resultsFile);

verifyEqual(testCase, height(actual.metrics), 18);
verifyEqual(testCase, unique(actual.metrics.sliceDimension), 3);
verifyEqual(testCase, unique(actual.metrics.sliceIndex), (1:3)');
verifyEqual(testCase, actual.metrics.slice_ms_ssim, ones(18, 1));
end

function data = synthetic_case(firstValue)
data = struct();
data.iterations = [1 2];
data.volumes = zeros(2, 2, 2, 2, "single");
data.volumes(:, :, :, 1) = firstValue;
data.volumes(:, :, :, 2) = firstValue + 1;
data.initialVolume = zeros(2, 2, 2, "single");
end

function data = synthetic_slice_case()
data = struct();
data.iterations = [1 2];
data.volumes = ones(32, 32, 3, 2, "single");
data.initialVolume = ones(32, 32, 3, "single");
end

function data = synthetic_constant_case()
data = struct();
data.iterations = [1 2];
data.volumes = ones(32, 32, 32, 2, "single");
data.initialVolume = ones(32, 32, 32, "single");
end

function data = synthetic_projection_data()
data = struct();
data.values = {single([1; 2]); single([2; 3])};
end

function options = synthetic_projection_options()
options = struct();
options.implementation = 2;
options.mrCompareInputImplementation = 2;
options.subsets = 1;
options.subset_type = 0;
options.listmode = false;
options.projector_type = 1;
options.nRowsD = 1;
options.nColsD = 1;
options.Nx = 2;
options.Ny = 2;
options.Nz = 2;
options.nMultiVolumes = 0;
options.useMaskBP = false;
options.SinM = single([2; 3]);
end

function metrics = synthetic_projection_metrics()
metrics = table( ...
    repmat("measurements", 6, 1), ...
    ["full_fov"; "full_fov"; "truncated"; "truncated"; ...
     "multiresolution"; "multiresolution"], ...
    [1; 2; 1; 2; 1; 2], ...
    [NaN; NaN; NaN; NaN; 2; 2], ...
    (-1:-1:-6)', ...
    VariableNames= ...
        ["referenceType" "model" "iteration" "voxelFactor" "log_likelihood"]);
end
