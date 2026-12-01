clear;clc

dataPrepDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(dataPrepDir);
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
setup_multiresolution_comparison();

sourceFile = string(getenv("OMEGA_XCAT_GROUND_TRUTH_BIN"));
if strlength(sourceFile) == 0
    error("mr_compare:XcatGroundTruthSource", ...
        "Set OMEGA_XCAT_GROUND_TRUTH_BIN to the XCAT activity binary file.");
end
if ~isfile(sourceFile)
    error("mr_compare:XcatGroundTruthSource", ...
        "XCAT activity binary file does not exist: %s", sourceFile);
end

scale = str2double(getenv("OMEGA_XCAT_ACTIVITY_SCALE_KBQ_PER_ML"));
if ~isfinite(scale) || scale <= 0
    error("mr_compare:XcatGroundTruthUnits", ...
        "Set OMEGA_XCAT_ACTIVITY_SCALE_KBQ_PER_ML to the validated physical conversion factor.");
end

outputDir = fullfile(repoRoot, "MultiResResults_XCAT_256fov_8i12s");
groundTruthFile = fullfile(outputDir, "XCAT_attenuation_map.mat");
if ~isfile(groundTruthFile)
    error("mr_compare:XcatGroundTruthTemplate", ...
        "Provide an existing XCAT MAT file at %s before preparing its ground truth.", ...
        groundTruthFile);
end

fileID = fopen(sourceFile, "r");
if fileID < 0
    error("mr_compare:XcatGroundTruthSource", ...
        "Could not open XCAT activity binary file: %s", sourceFile);
end
cleanupFile = onCleanup(@() fclose(fileID));
ground_truth = fread(fileID, 256 * 256 * 192, "float32=>single");
if numel(ground_truth) ~= 256 * 256 * 192
    error("mr_compare:XcatGroundTruthSize", ...
        "Expected %d float32 values in %s, found %d.", ...
        256 * 256 * 192, sourceFile, numel(ground_truth));
end
clear cleanupFile
ground_truth = reshape(ground_truth, 256, 256, 192);
ground_truth = flipud(ground_truth);
ground_truth = rot90(ground_truth);
ground_truth = flip(ground_truth, 3);

axialShift = 0;
ground_truth = padarray(ground_truth, [0 0 64 + axialShift], 0, "pre");
ground_truth = padarray(ground_truth, [0 0 64 - axialShift], 0, "post");
ground_truth = ground_truth(:, :, floor((size(ground_truth, 3) - 256) / 2) + (1:256));

ground_truth = ground_truth * scale;

save(groundTruthFile, "ground_truth", "-append");
fprintf("Saved scaled XCAT ground truth to %s. Prepare a separate LV mask with create_xcat_lv_mask.\n", groundTruthFile);
