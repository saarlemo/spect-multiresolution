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

% SPECT can provide a compact detector-head mask with one plane per head.
% DetectorVector selects the head-specific plane for each SinM projection.
if isfield(param, "SPECT") && param.SPECT ...
        && isfield(param, "nHeads") && ~isempty(param.nHeads)
    detectorHeadCount = projectionBinCount * double(param.nHeads);
    if numel(mask) == detectorHeadCount ...
        && mod(measurementCount, projectionBinCount) == 0
        projectionCount = measurementCount / projectionBinCount;
        if ~isfield(param, "DetectorVector") || isempty(param.DetectorVector)
            error("mr_compare:ProjectionCalibrationDetectorVector", ...
                "A detector-head mask requires one DetectorVector entry per projection.");
        end
        detectorVector = double(param.DetectorVector(:));
        if numel(detectorVector) ~= projectionCount ...
                || any(~isfinite(detectorVector)) ...
                || any(detectorVector ~= fix(detectorVector)) ...
                || any(detectorVector < 0 | detectorVector >= double(param.nHeads))
            error("mr_compare:ProjectionCalibrationDetectorVector", ...
                "DetectorVector must contain one valid zero-based head index per projection.");
        end
        byHead = reshape(logical(mask), projectionBinCount, double(param.nHeads));
        byProjection = byHead(:, detectorVector + 1);
        included = byProjection(:);
        return
    end
end

error("mr_compare:ProjectionCalibrationMaskSize", ...
    "maskFP contains %d values but the measurement domain contains %d.", ...
    numel(mask), measurementCount);
end
