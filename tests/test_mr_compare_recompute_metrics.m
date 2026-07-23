function tests = test_mr_compare_recompute_metrics
tests = functiontests(localfunctions);
end

function testRecomputesImageAndUpdateMetricsAndRetainsProjectionMetrics(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

resultsFile = fullfile(outputDir, "synthetic_results.mat");
iterationVolumeFile = fullfile(outputDir, "synthetic_highres_iterations.mat");
metricsFile = fullfile(outputDir, "synthetic_metrics.csv");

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
iterationVolumes.naive = synthetic_case(3);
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
results.metricsFile = metricsFile;
results.metrics = synthetic_projection_metrics();
save(resultsFile, "results", "-v7.3");

actual = mr_compare_recompute_metrics(resultsFile);

verifyEqual(testCase, height(actual.metrics), 18);
fullFirst = actual.metrics.referenceType == "true_ground_truth" ...
    & actual.metrics.model == "full_fov" ...
    & actual.metrics.iteration == 1;
verifyEqual(testCase, actual.metrics.rmse(fullFirst), 1, "AbsTol", 1e-12);

fullFirstUpdate = actual.metrics.referenceType == "previous_iteration" ...
    & actual.metrics.model == "full_fov" ...
    & actual.metrics.iteration == 1;
verifyEqual(testCase, actual.metrics.update_rmse(fullFirstUpdate), 2, "AbsTol", 1e-12);

measurementRows = actual.metrics.referenceType == "measurements";
verifyEqual(testCase, nnz(measurementRows), 6);
verifyEqual(testCase, actual.metrics.log_likelihood(measurementRows), (-1:-1:-6)');
verifyTrue(testCase, isfile(metricsFile));

reloaded = load(resultsFile, "results");
verifyEqual(testCase, reloaded.results.metrics, actual.metrics);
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
iterationVolumes.naive = synthetic_case(3);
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

function data = synthetic_case(firstValue)
data = struct();
data.iterations = [1 2];
data.volumes = zeros(2, 2, 2, 2, "single");
data.volumes(:, :, :, 1) = firstValue;
data.volumes(:, :, :, 2) = firstValue + 1;
data.initialVolume = zeros(2, 2, 2, "single");
end

function metrics = synthetic_projection_metrics()
metrics = table( ...
    repmat("measurements", 6, 1), ...
    ["full_fov"; "full_fov"; "naive"; "naive"; ...
     "multiresolution"; "multiresolution"], ...
    [1; 2; 1; 2; 1; 2], ...
    [NaN; NaN; NaN; NaN; 2; 2], ...
    (-1:-1:-6)', ...
    VariableNames= ...
        ["referenceType" "model" "iteration" "voxelFactor" "log_likelihood"]);
end
