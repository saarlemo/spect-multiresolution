function tests = test_mr_compare_vector_pdf
tests = functiontests(localfunctions);
end

function testSliceAndFullFovPdfsContainNoRasterImageObjects(testCase)
outputDir = string(tempname);
mkdir(outputDir);
testCase.addTeardown(@() rmdir(outputDir, "s"));

cfg = mr_compare_config();
cfg.outputDir = outputDir;
cfg.experimentName = "vector_pdf";
cfg.sliceDimension = 3;
cfg.sliceIndex = 1;
cfg.slicePlotIteration = 1;
cfg.sliceClim = [];
cfg.shareSliceColorScale = false;
cfg.sliceFigureSize = [240 240];
cfg.showPlotTitles = false;

caseVolumes = struct();
caseVolumes.truncated = reshape(single(1:64), [8 8 1]);
sliceFiles = mr_compare_save_slices([], caseVolumes, cfg);
verifyFalse(testCase, pdf_contains_raster_image(sliceFiles(1)));

sliceData = struct( ...
    "image", reshape(single(1:100), [10 10]), ...
    "highResolutionRectangle", [2.5 2.5 5 5], ...
    "reconstructionIteration", 1, ...
    "fullFovSliceIndex", 1);
fullFovFile = mr_compare_save_full_recon_slice( ...
    sliceData, cfg, "full_fov", "Full FOV");
verifyFalse(testCase, pdf_contains_raster_image(fullFovFile));
end

function tf = pdf_contains_raster_image(fileName)
fileId = fopen(fileName, "r");
if fileId < 0
    error("mr_compare:PdfReadFailed", "Could not read %s.", fileName);
end
cleanup = onCleanup(@() fclose(fileId));
pdfText = char(transpose(fread(fileId, "*uint8")));
tf = ~isempty(strfind(pdfText, "/Subtype /Image")); %#ok<STREMP>
end
