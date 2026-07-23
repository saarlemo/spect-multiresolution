function tests = test_mr_compare_pdf_export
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

function tf = pdf_contains_token(fileName, token)
fileId = fopen(fileName, "r");
if fileId < 0
    error("mr_compare:PdfReadFailed", "Could not read %s.", fileName);
end
cleanup = onCleanup(@() fclose(fileId));
pdfText = char(transpose(fread(fileId, "*uint8")));
tf = ~isempty(strfind(pdfText, token)); %#ok<STREMP>
end
