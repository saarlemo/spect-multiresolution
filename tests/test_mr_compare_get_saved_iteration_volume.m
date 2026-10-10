function tests = test_mr_compare_get_saved_iteration_volume
suiteDir = fileparts(fileparts(mfilename("fullpath")));
addpath(suiteDir);
setup_multiresolution_comparison();
tests = functiontests(localfunctions);
end

function testImplementation2NtThenSaveLayout(testCase)
pz = reshape(single(1:48), [2 2 3 1 4]);
volume = mr_compare_get_saved_iteration_volume(pz, 1:4, 3);

verifyEqual(testCase, volume, squeeze(pz(:, :, :, 1, 3)));
end

function testImplementation2SelectsFirstTimestep(testCase)
pz = reshape(single(1:96), [2 2 3 2 4]);
volume = mr_compare_get_saved_iteration_volume(pz, 1:4, 2);

verifyEqual(testCase, volume, squeeze(pz(:, :, :, 1, 2)));
end

function testLegacyFourDimensionalSaveLayout(testCase)
pz = reshape(single(1:48), [2 2 3 4]);
volume = mr_compare_get_saved_iteration_volume(pz, 1:4, 3);

verifyEqual(testCase, volume, squeeze(pz(:, :, :, 3)));
end

function testLegacySaveThenTimestepLayout(testCase)
pz = reshape(single(1:96), [2 2 3 4 2]);
volume = mr_compare_get_saved_iteration_volume(pz, 1:4, 3);

verifyEqual(testCase, volume, squeeze(pz(:, :, :, 3, 1)));
end
