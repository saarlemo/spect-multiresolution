function tests = test_mr_compare_assemble_multiresolution_volume
suiteDir = fileparts(fileparts(mfilename("fullpath")));
addpath(suiteDir);
setup_multiresolution_comparison();
tests = functiontests(localfunctions);
end

function testCoarseConcentrationIsNotScaledByVoxelVolume(testCase)
param = struct();
param.dx = single([1 2]);
param.dy = single([1 2]);
param.dz = single([1 2]);
param.totalFOVxmin = 0;
param.totalFOVymin = 0;
param.totalFOVzmin = 0;
param.NxFull = 4;
param.NyFull = 4;
param.NzFull = 4;
param.FOVa_x = single([2 4]);
param.FOVa_y = single([2 4]);
param.axial_fov = single([2 4]);
param.bx = single([0 0]);
param.by = single([0 0]);
param.bz = single([0 0]);

actual = mr_compare_assemble_multiresolution_volume( ...
    {repmat(single(5), [2 2 2]), repmat(single(7), [2 2 2])}, param);

verifySize(testCase, actual, [4 4 4]);
verifyEqual(testCase, actual, repmat(single(7), [4 4 4]));
end

function testMatlabSlabBoundsProvideFullFovOrigin(testCase)
param = struct();
param.dx = single([1 1]);
param.dy = single([1 1]);
param.dz = single([1 1]);
param.NxFull = 4;
param.NyFull = 4;
param.NzFull = 4;
param.FOVa_x = single([2 2]);
param.FOVa_y = single([2 2]);
param.axial_fov = single([2 2]);
param.bx = single([1 0]);
param.by = single([1 0]);
param.bz = single([1 0]);

actual = mr_compare_assemble_multiresolution_volume( ...
    {repmat(single(5), [2 2 2]), repmat(single(7), [2 2 2])}, param);

verifySize(testCase, actual, [4 4 4]);
verifyEqual(testCase, actual(1, 1, 1), single(7));
verifyEqual(testCase, actual(3, 3, 3), single(5));
verifyEqual(testCase, actual(4, 4, 4), single(0));
end

function testSinglePrecisionHalfVoxelSlabPreservesItsLastPlane(testCase)
param = struct();
param.dx = single([4.92 4.92 4.92]);
param.dy = single([4.92 4.92 4.92]);
param.dz = single([4.92 4.92 4.92]);
param.FOVxOrig = 78.72;
param.FOVyOrig = 78.72;
param.axialFOVOrig = 59.04;
param.NxOrig = 16;
param.NyOrig = 16;
param.NzOrig = 12;
param.NxFull = 2;
param.NyFull = 2;
param.NzFull = 128;
param.FOVa_x = [9.84 9.84 9.84];
param.FOVa_y = [9.84 9.84 9.84];
param.axial_fov = [302.58 59.04 268.14];
param.bx = [0 0 0];
param.by = [0 0 0];
param.bz = [0 302.58 361.62];

actual = mr_compare_assemble_multiresolution_volume( ...
    {ones(2, 2, 62, 'single'), 2 * ones(2, 2, 12, 'single'), ...
     3 * ones(2, 2, 55, 'single')}, param);

verifySize(testCase, actual, [2 2 128]);
verifyEqual(testCase, actual(:, :, 62), ones(2, 2, 'single'));
verifyEqual(testCase, actual(:, :, 63:74), 2 * ones(2, 2, 12, 'single'));
verifyEqual(testCase, actual(:, :, 75:128), 3 * ones(2, 2, 54, 'single'));
end
