function tests = test_mr_compare_projection_mask
suiteDir = fileparts(fileparts(mfilename("fullpath")));
addpath(suiteDir);
setup_multiresolution_comparison();
tests = functiontests(localfunctions);
end

function testDetectorHeadMaskFollowsProjectionHeadVector(testCase)
param = struct();
param.SPECT = true;
param.nRowsD = 2;
param.nColsD = 2;
param.nHeads = 3;
param.nProjections = 4;
param.useMaskFP = true;
param.DetectorVector = uint32([2; 0; 1; 2]);
param.maskFP = false(2, 2, 3);
param.maskFP(:, :, 1) = logical([1 0; 0 1]);
param.maskFP(:, :, 2) = logical([0 1; 1 0]);
param.maskFP(:, :, 3) = logical([1 1; 0 0]);

actual = mr_compare_projection_mask(param, 16);
expected = logical([1; 0; 1; 0; 1; 0; 0; 1; 0; 1; 1; 0; 1; 0; 1; 0]);
verifyEqual(testCase, actual, expected);
end

function testDetectorHeadMaskRequiresValidProjectionMapping(testCase)
param = struct( ...
    "SPECT", true, ...
    "nRowsD", 2, ...
    "nColsD", 2, ...
    "nHeads", 3, ...
    "nProjections", 4, ...
    "useMaskFP", true, ...
    "maskFP", true(2, 2, 3), ...
    "DetectorVector", uint32([0; 3; 1]));

verifyError(testCase, @() mr_compare_projection_mask(param, 16), ...
    "mr_compare:ProjectionCalibrationDetectorVector");
end
