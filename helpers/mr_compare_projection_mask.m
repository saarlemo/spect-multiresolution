function included = mr_compare_projection_mask(param, measurementCount)
%MR_COMPARE_PROJECTION_MASK Expand supported OMEGA FP masks to SinM order.

included = true(measurementCount, 1);
if ~isfield(param, "useMaskFP") || ~param.useMaskFP ...
        || ~isfield(param, "maskFP") || isempty(param.maskFP)
    return
end
mask = param.maskFP;
if iscell(mask)
    if numel(mask) ~= 1
        error("mr_compare:ProjectionCalibrationStaticOnly", ...
            "maskFP contains multiple measurement partitions.");
    end
    mask = mask{1};
end
if ~isnumeric(mask) && ~islogical(mask)
    error("mr_compare:ProjectionCalibrationDataType", ...
        "maskFP must be numeric or logical.");
end
mask = mask(:);
if isscalar(mask)
    included(:) = logical(mask);
    return
end
if numel(mask) == measurementCount
    included = logical(mask);
    return
end

projectionBinCount = double(param.nRowsD) * double(param.nColsD);
if numel(mask) == projectionBinCount ...
        && mod(measurementCount, projectionBinCount) == 0
    included = repmat(logical(mask), measurementCount / projectionBinCount, 1);
    return
end

% SPECT can provide a detector-head mask with one plane per head. SinM is
% stored as detector rows, detector columns, heads, then projection frames,
% so the detector-head mask repeats as a whole for each frame.
if isfield(param, "SPECT") && param.SPECT ...
        && isfield(param, "nHeads") && ~isempty(param.nHeads)
    detectorHeadCount = projectionBinCount * double(param.nHeads);
    if numel(mask) == detectorHeadCount ...
            && mod(measurementCount, detectorHeadCount) == 0
        included = repmat(logical(mask), measurementCount / detectorHeadCount, 1);
        return
    end
end

error("mr_compare:ProjectionCalibrationMaskSize", ...
    "maskFP contains %d values but the measurement domain contains %d.", ...
    numel(mask), measurementCount);
end
