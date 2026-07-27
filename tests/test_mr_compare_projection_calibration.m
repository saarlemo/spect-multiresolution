function tests = test_mr_compare_projection_calibration
tests = functiontests(localfunctions);
end

function testGainUsesNetMeasuredToProjectedCountRatio(testCase)
measured = [12; 18; 30];
additive = [2; 3; 5];
projected = [1; 2; 2];

actual = mr_compare_projection_calibration_gain( ...
    measured, additive, projected, true(3, 1));

verifyEqual(testCase, actual.gain, 10, "AbsTol", 1e-12);
verifyEqual(testCase, actual.netMeasuredCounts, 50, "AbsTol", 1e-12);
verifyEqual(testCase, actual.calibratedProjectedCounts, 50, "AbsTol", 1e-12);
verifyEqual(testCase, actual.groundTruthUnits, "kBq/mL");
verifyEqual(testCase, actual.reconstructionUnits, "kBq/mL");
end

function testExcludedProjectionBinsDoNotAffectGain(testCase)
measured = [12; 1e6; 18];
additive = [2; 0; 3];
projected = [1; 1; 2];
included = [true; false; true];

actual = mr_compare_projection_calibration_gain( ...
    measured, additive, projected, included);

verifyEqual(testCase, actual.gain, 25 / 3, "AbsTol", 1e-12);
verifyEqual(testCase, actual.includedBins, 2);
verifyEqual(testCase, actual.totalBins, 3);
end

function testNonpositiveNetCountsAreRejected(testCase)
verifyError(testCase, @() mr_compare_projection_calibration_gain( ...
    [1; 2], [2; 2], [1; 1], true(2, 1)), ...
    "mr_compare:ProjectionCalibrationNonpositiveNetCounts");
end

function testMismatchedInputsAreRejected(testCase)
verifyError(testCase, @() mr_compare_projection_calibration_gain( ...
    [1; 2], 0, [1; 1], true(2, 1)), ...
    "mr_compare:ProjectionCalibrationSizeMismatch");
end
