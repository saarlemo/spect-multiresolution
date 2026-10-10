function tests = test_mr_compare_active_unknowns
suiteDir = fileparts(fileparts(mfilename("fullpath")));
addpath(suiteDir);
setup_multiresolution_comparison();
tests = functiontests(localfunctions);
end

function testMultiresolutionMaskIsSummedByFinalizedVolume(testCase)
options = struct();
options.Nx = [2 1 1];
options.Ny = [2 2 2];
options.Nz = [2 1 1];
options.nMultiVolumes = 2;
options.partitions = 1;
options.useMaskBP = true;
options.maskBP = uint8([ ...
    1 1 0 0 1 0 1 0, ... % Main volume: 4 / 8.
    1 0, ...             % Axial-negative volume: 1 / 2.
    1 1]);               % Axial-positive volume: 2 / 2.

report = mr_compare_active_unknowns(options, "multiresolution", 4);

verifyEqual(testCase, report.volumeIndex, [0; 1; 2]);
verifyEqual(testCase, report.volumeRole, ...
    ["main"; "axial_negative"; "axial_positive"]);
verifyEqual(testCase, report.activeVoxels, [4; 1; 2]);
verifyEqual(testCase, report.totalVoxels, [8; 2; 2]);
verifyEqual(testCase, report.methodActiveVoxels, repmat(7, 3, 1));
verifyEqual(testCase, report.methodTotalVoxels, repmat(12, 3, 1));
end

function testConventional2dMaskIsAppliedAcrossAxialSlices(testCase)
options = struct();
options.Nx = 2;
options.Ny = 3;
options.Nz = 4;
options.nMultiVolumes = 0;
options.partitions = 1;
options.useMaskBP = true;
options.maskBP = uint8([1 0 1; 0 1 0]);

report = mr_compare_active_unknowns(options, "truncated", NaN);

verifyEqual(testCase, report.activeVoxels, 12);
verifyEqual(testCase, report.totalVoxels, 24);
verifyEqual(testCase, report.activeFraction, 0.5);
verifyEqual(testCase, report.methodActiveVoxels, 12);
end

function testMaskDisabledMeansEveryUnknownIsActive(testCase)
options = struct();
options.Nx = [3 2 2 1 1];
options.Ny = [3 1 1 2 2];
options.Nz = [2 2 2 2 2];
options.nMultiVolumes = 4;
options.partitions = 1;
options.useMaskBP = false;

report = mr_compare_active_unknowns(options, "multiresolution", 2);
expected = double(options.Nx .* options.Ny .* options.Nz)';

verifyEqual(testCase, report.activeVoxels, expected);
verifyEqual(testCase, report.totalVoxels, expected);
verifyEqual(testCase, report.methodActiveVoxels, ...
    repmat(sum(expected), height(report), 1));
end

function testDynamicMasksAreReportedPerPartition(testCase)
options = struct();
options.Nx = 2;
options.Ny = 2;
options.Nz = 2;
options.nMultiVolumes = 0;
options.partitions = 2;
options.useMaskBP = true;
options.maskBP = { ...
    uint8([1 1; 0 0]); ...
    uint8([1 1; 1 0])};

report = mr_compare_active_unknowns(options, "truncated", NaN);

verifyEqual(testCase, report.partition, [1; 2]);
verifyEqual(testCase, report.activeVoxels, [4; 6]);
verifyEqual(testCase, report.methodActiveVoxels, [4; 6]);
end
