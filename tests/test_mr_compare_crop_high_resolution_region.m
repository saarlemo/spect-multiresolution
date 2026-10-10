function tests = test_mr_compare_crop_high_resolution_region
suiteDir = fileparts(fileparts(mfilename("fullpath")));
addpath(suiteDir);
setup_multiresolution_comparison();
tests = functiontests(localfunctions);
end

function testFractionalVoxelOffsetInterpolatesAtPhysicalCenters(testCase)
fullParam = struct( ...
    'Nx', 8, 'Ny', 8, 'Nz', 8, ...
    'FOVa_x', 8, 'FOVa_y', 8, 'axial_fov', 8, ...
    'oOffsetX', 0, 'oOffsetY', 0, 'oOffsetZ', 0);
highParam = struct( ...
    'NxOrig', 4, 'NyOrig', 4, 'NzOrig', 4, ...
    'FOVxOrig', 4, 'FOVyOrig', 4, 'axialFOVOrig', 4, ...
    'oOffsetX', 0, 'oOffsetY', 0, 'oOffsetZ', 0.5);

fullZCenters = (-4 + 0.5) + (0:7);
fullVolume = repmat(reshape(single(fullZCenters), 1, 1, 8), 8, 8, 1);
[cropped, region] = mr_compare_crop_high_resolution_region(fullVolume, highParam, fullParam);

highZCenters = (-1.5 + 0.5) + (0:3);
verifySize(testCase, cropped, [4 4 4]);
verifyEqual(testCase, squeeze(cropped(1, 1, :)), single(highZCenters(:)), 'AbsTol', 1e-6);
verifyEqual(testCase, region.alignmentResidualVoxels(3), -0.5, 'AbsTol', 1e-12);
end

function testIntegerAlignedGridRemainsAnExactCrop(testCase)
fullParam = struct( ...
    'Nx', 8, 'Ny', 8, 'Nz', 8, ...
    'FOVa_x', 8, 'FOVa_y', 8, 'axial_fov', 8, ...
    'oOffsetX', 0, 'oOffsetY', 0, 'oOffsetZ', 0);
highParam = struct( ...
    'NxOrig', 4, 'NyOrig', 4, 'NzOrig', 4, ...
    'FOVxOrig', 4, 'FOVyOrig', 4, 'axialFOVOrig', 4, ...
    'oOffsetX', 0, 'oOffsetY', 0, 'oOffsetZ', 0);
fullVolume = reshape(single(1:8^3), 8, 8, 8);
[cropped, region] = mr_compare_crop_high_resolution_region(fullVolume, highParam, fullParam);

expected = fullVolume(3:6, 3:6, 3:6);
verifyEqual(testCase, cropped, expected);
verifyEqual(testCase, region.alignmentResidualVoxels, [0 0 0], 'AbsTol', 1e-12);
end
