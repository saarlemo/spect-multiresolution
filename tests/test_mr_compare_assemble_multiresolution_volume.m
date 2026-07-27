function tests = test_mr_compare_assemble_multiresolution_volume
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
