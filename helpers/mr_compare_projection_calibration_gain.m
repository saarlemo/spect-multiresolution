function calibration = mr_compare_projection_calibration_gain(measured, additive, projected, included)
%MR_COMPARE_PROJECTION_CALIBRATION_GAIN Estimate one projection-space gain.
%
% measured and additive are in detected counts. projected is the forward
% projection of a ground-truth volume expressed in kBq/mL, computed with
% OMEGA's global_correction_factor fixed to one.

measured = double(measured(:));
additive = double(additive(:));
projected = double(projected(:));
if nargin < 4 || isempty(included)
    included = true(size(measured));
else
    included = logical(included(:));
end

expectedLength = numel(measured);
if numel(additive) ~= expectedLength || numel(projected) ~= expectedLength ...
        || numel(included) ~= expectedLength
    error("mr_compare:ProjectionCalibrationSizeMismatch", ...
        "Measured, additive, projected, and included arrays must have equal lengths.");
end
if ~any(included)
    error("mr_compare:ProjectionCalibrationEmptyDomain", ...
        "Projection calibration has no included measurement bins.");
end

finiteIncluded = isfinite(measured) & isfinite(additive) & isfinite(projected);
if any(included & ~finiteIncluded)
    error("mr_compare:ProjectionCalibrationNonfinite", ...
        "Projection calibration inputs contain nonfinite values in included bins.");
end
if any(measured(included) < 0)
    error("mr_compare:ProjectionCalibrationNegativeMeasurements", ...
        "Projection calibration measurements must be nonnegative.");
end
if any(additive(included) < 0)
    error("mr_compare:ProjectionCalibrationNegativeAdditive", ...
        "Projection calibration additive predictions must be nonnegative.");
end

negativeTolerance = 1e-6 * max(1, max(abs(projected(included))));
if any(projected(included) < -negativeTolerance)
    error("mr_compare:ProjectionCalibrationNegativeProjection", ...
        "The ground-truth forward projection contains negative values.");
end
projected = max(projected, 0);

measuredCounts = sum(measured(included));
additiveCounts = sum(additive(included));
netMeasuredCounts = measuredCounts - additiveCounts;
uncalibratedProjectedCounts = sum(projected(included));
if netMeasuredCounts <= 0
    error("mr_compare:ProjectionCalibrationNonpositiveNetCounts", ...
        "Measured counts minus additive counts must be positive; got %.9g.", ...
        netMeasuredCounts);
end
if uncalibratedProjectedCounts <= 0
    error("mr_compare:ProjectionCalibrationNonpositiveProjection", ...
        "The included ground-truth forward projection must have a positive sum.");
end

gain = netMeasuredCounts / uncalibratedProjectedCounts;
if ~isfinite(gain) || gain <= 0
    error("mr_compare:ProjectionCalibrationInvalidGain", ...
        "Projection calibration produced an invalid gain: %.9g.", gain);
end

calibration = struct();
calibration.gain = gain;
calibration.groundTruthUnits = "kBq/mL";
calibration.reconstructionUnits = "kBq/mL";
calibration.formula = "(sum(measured)-sum(additive))/sum(A*groundTruth)";
calibration.measuredCounts = measuredCounts;
calibration.additiveCounts = additiveCounts;
calibration.netMeasuredCounts = netMeasuredCounts;
calibration.uncalibratedProjectedCounts = uncalibratedProjectedCounts;
calibration.calibratedProjectedCounts = gain * uncalibratedProjectedCounts;
calibration.includedBins = nnz(included);
calibration.totalBins = numel(included);
end
