function tests = test_mr_compare_backprojection_mask
suiteDir = fileparts(fileparts(mfilename("fullpath")));
addpath(suiteDir);
setup_multiresolution_comparison();
tests = functiontests(localfunctions);
end

function testLoaderStyle2DMaskUsesShiftedXcatRegion(testCase)
fullMask = false(128, 128);
fullMask(51, 25) = true;
fullMask(98, 72) = true;
fullMask(41, 41) = true; % Would be selected by an incorrect centered crop.

cropped = mr_compare_crop_backprojection_mask( ...
    fullMask, xcat_region(), [128 128 128], [48 48 48]);

verifyEqual(testCase, size(cropped), [48 48]);
verifyClass(testCase, cropped, "uint8");
verifyEqual(testCase, nnz(cropped), 2);
verifyEqual(testCase, cropped(1, 1), uint8(1));
verifyEqual(testCase, cropped(end, end), uint8(1));
end

function testXcatPhysicalGeometryProducesShiftedRegion(testCase)
highParam = struct( ...
    "NxOrig", 48, "NyOrig", 48, "NzOrig", 48, ...
    "FOVxOrig", 48 * 2.46, "FOVyOrig", 48 * 2.46, ...
    "axialFOVOrig", 48 * 2.46, ...
    "oOffsetX", 10 * 2.46, "oOffsetY", -16 * 2.46, ...
    "oOffsetZ", 14 * 2.46);
fullParam = struct( ...
    "Nx", 128, "Ny", 128, "Nz", 128, ...
    "FOVa_x", 128 * 2.46, "FOVa_y", 128 * 2.46, ...
    "axial_fov", 128 * 2.46, ...
    "oOffsetX", 0, "oOffsetY", 0, "oOffsetZ", 0);

region = mr_compare_high_resolution_region(highParam, fullParam);

verifyEqual(testCase, region.x, [51 98]);
verifyEqual(testCase, region.y, [25 72]);
verifyEqual(testCase, region.z, [55 102]);
end

function test3DCellMasksUseSamePhysicalRegion(testCase)
first = false(128, 128, 128);
first(51, 25, 55) = true;
first(98, 72, 102) = true;
first(41, 41, 41) = true;
second = circshift(first, [1 1 1]);

cropped = mr_compare_crop_backprojection_mask( ...
    {first; second}, xcat_region(), [128 128 128], [48 48 48]);

verifySize(testCase, cropped, [2 1]);
verifyEqual(testCase, size(cropped{1}), [48 48 48]);
verifyEqual(testCase, nnz(cropped{1}), 2);
verifyEqual(testCase, cropped{1}(1, 1, 1), uint8(1));
verifyEqual(testCase, cropped{1}(end, end, end), uint8(1));
verifyEqual(testCase, cropped{2}(2, 2, 2), uint8(1));
end

function testTruncatedOptionsCropMaskBeforeProjectorConstruction(testCase)
baseOptions = synthetic_base_options();
baseOptions.maskBP = false(128, 128);
baseOptions.maskBP(51, 25) = true;
expectedAttenuation = reshape(single(1:48^3), [48 48 48]);
baseOptions.vaimennus = zeros(128, 128, 128, "single");
baseOptions.vaimennus(51:98, 25:72, 55:102) = expectedAttenuation;
cfg = mr_compare_config();
cfg.reconstructionIterations = 1;
cfg.comparisonIterations = 1;

options = mr_compare_make_truncated_options(baseOptions, cfg, xcat_region());

verifyEqual(testCase, double([options.Nx options.Ny options.Nz]), [48 48 48]);
verifyEqual(testCase, size(options.maskBP), [48 48]);
verifyEqual(testCase, options.maskBP(1, 1), uint8(1));
verifyEqual(testCase, size(options.vaimennus), [48 48 48]);
verifyEqual(testCase, options.vaimennus, expectedAttenuation);
end

function region = xcat_region()
region = struct("x", [51 98], "y", [25 72], "z", [55 102]);
end

function options = synthetic_base_options()
options = struct();
options.Nx = uint32(128);
options.Ny = uint32(128);
options.Nz = uint32(128);
options.FOVa_x = 128 * 2.46;
options.FOVa_y = 128 * 2.46;
options.axial_fov = 128 * 2.46;
options.NxOrig = uint32(48);
options.NyOrig = uint32(48);
options.NzOrig = uint32(48);
options.FOVxOrig = 48 * 2.46;
options.FOVyOrig = 48 * 2.46;
options.axialFOVOrig = 48 * 2.46;
options.oOffsetX = 10 * 2.46;
options.oOffsetY = -16 * 2.46;
options.oOffsetZ = 14 * 2.46;
options.eFOVSize = [128 128 128] * 2.46;
options.eFOVShift = [-10 16 -14] * 2.46;
options.x0 = ones(48, 48, 48, "single");
end
