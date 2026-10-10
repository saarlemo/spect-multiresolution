function tests = test_mr_compare_pdf_export
suiteDir = fileparts(fileparts(mfilename("fullpath")));
addpath(suiteDir);
setup_multiresolution_comparison();
tests = functiontests(localfunctions);
end

function testReconstructionsUseHybridPdfWithSearchableText(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "hybrid_pdf";
cfg.sliceDimension = 3;
cfg.sliceIndex = 1;
cfg.slicePlotIteration = 1;
cfg.sliceClim = [];
cfg.shareSliceColorScale = false;
cfg.sliceFigureSize = [240 240];
cfg.showPlotTitles = true;
cfg.useLatexInterpreter = true;

caseVolumes = struct();
caseVolumes.truncated = reshape(single(1:64), [8 8 1]);
sliceFiles = mr_compare_save_slices([], caseVolumes, cfg);
verifyTrue(testCase, pdf_contains_token(sliceFiles(1), "/Subtype /Image"));
verifyTrue(testCase, pdf_contains_token(sliceFiles(1), "/ToUnicode"));

sliceData = struct( ...
    "image", reshape(single(1:100), [10 10]), ...
    "highResolutionRectangle", [2.5 2.5 5 5], ...
    "reconstructionIteration", 1, ...
    "fullFovSliceIndex", 1);
fullFovFile = mr_compare_save_full_recon_slice( ...
    sliceData, cfg, "full_fov", "Full FOV");
verifyTrue(testCase, pdf_contains_token(fullFovFile, "/Subtype /Image"));
verifyTrue(testCase, pdf_contains_token(fullFovFile, "/ToUnicode"));
end

function testMetricPdfRemainsFullyVectorWithSearchableLatexText(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "metric_pdf";
cfg.metricTimingFigureSize = [300 240];
cfg.showPlotTitles = true;
cfg.useLatexInterpreter = true;

metrics = table( ...
    repmat("true_ground_truth", 2, 1), ...
    repmat("truncated", 2, 1), ...
    [1; 2], ...
    [NaN; NaN], ...
    [0.5; 0.75], ...
    VariableNames= ...
        ["referenceType" "model" "iteration" "voxelFactor" "ms_ssim"]);
metricFiles = mr_compare_plot_metrics(metrics, cfg);

verifyNumElements(testCase, metricFiles, 1);
verifyFalse(testCase, pdf_contains_token(metricFiles(1), "/Subtype /Image"));
verifyTrue(testCase, pdf_contains_token(metricFiles(1), "/ToUnicode"));
end

function testLogLikelihoodHasNoNormalizedExportAndExcludesTruncatedFov(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "log_likelihood_policy";
cfg.metricTimingFigureSize = [300 240];
cfg.showPlotTitles = false;
cfg.useLatexInterpreter = true;

metrics = table( ...
    repmat("measurements", 4, 1), ...
    ["truncated"; "full_fov"; "truncated"; "full_fov"], ...
    [1; 1; 2; 2], ...
    [NaN; NaN; NaN; NaN], ...
    [-20; -10; -15; -5], ...
    VariableNames= ...
        ["referenceType" "model" "iteration" "voxelFactor" "log_likelihood"]);
metricFiles = mr_compare_plot_metrics(metrics, cfg);

verifyNumElements(testCase, metricFiles, 1);
verifyEqual(testCase, metricFiles(1), ...
    fullfile(outputDir, "log_likelihood_policy_measurements_log_likelihood.pdf"));
verifyEmpty(testCase, dir(fullfile(outputDir, "*normalized*")));

truncatedOnly = metrics(metrics.model == "truncated", :);
verifyEmpty(testCase, mr_compare_plot_metrics(truncatedOnly, cfg));
end

function testMetricClassAndMethodOrder(testCase)
verifyEqual(testCase, mr_compare_metric_plot_class("log_likelihood"), ...
    "exclude_truncated_fov");
verifyEqual(testCase, mr_compare_metric_plot_class("ms_ssim"), ...
    "all_reconstructions");

actual = mr_compare_order_method_names( ...
    ["truncated" "multires_8x" "full_fov" "multires_2x" "other"]);
verifyEqual(testCase, actual, ...
    ["full_fov"; "multires_2x"; "multires_8x"; "other"; "truncated"]);
end

function testSliceMsSsimDistributionPdfIsVector(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "slice_distribution";
cfg.metricTimingFigureSize = [420 280];
cfg.showPlotTitles = true;
cfg.useLatexInterpreter = true;

numberOfSlices = 24;
numberOfIterations = 2;
numberOfMethods = 3;
rowsPerMethod = numberOfSlices * numberOfIterations;
referenceType = repmat("true_ground_truth", rowsPerMethod * numberOfMethods, 1);
model = [ ...
    repmat("truncated", rowsPerMethod, 1); ...
    repmat("full_fov", rowsPerMethod, 1); ...
    repmat("multiresolution", rowsPerMethod, 1)];
iteration = repmat(repelem([1; 4], numberOfSlices), numberOfMethods, 1);
voxelFactor = [ ...
    NaN(2 * rowsPerMethod, 1); ...
    repmat(2, rowsPerMethod, 1)];
sliceDimension = repmat(3, rowsPerMethod * numberOfMethods, 1);
sliceIndex = repmat(repmat((1:numberOfSlices)', numberOfIterations, 1), numberOfMethods, 1);
sliceMsSsim = 0.45 + 0.5 * ...
    (1:rowsPerMethod * numberOfMethods)' / (rowsPerMethod * numberOfMethods);
metrics = table(referenceType, model, iteration, voxelFactor, ...
    sliceDimension, sliceIndex, sliceMsSsim, ...
    VariableNames=["referenceType" "model" "iteration" "voxelFactor" ...
        "sliceDimension" "sliceIndex" "slice_ms_ssim"]);

metricFiles = mr_compare_plot_metrics(metrics, cfg);

verifyNumElements(testCase, metricFiles, 1);
verifyFalse(testCase, pdf_contains_token(metricFiles(1), "/Subtype /Image"));
verifyTrue(testCase, pdf_contains_token(metricFiles(1), "/ToUnicode"));
end

function tf = pdf_contains_token(fileName, token)
fileId = fopen(fileName, "r");
if fileId < 0
    error("mr_compare:PdfReadFailed", "Could not read %s.", fileName);
end
cleanup = onCleanup(@() fclose(fileId));
pdfText = char(transpose(fread(fileId, "*uint8")));
tf = ~isempty(strfind(pdfText, token)); %#ok<STREMP>
end
