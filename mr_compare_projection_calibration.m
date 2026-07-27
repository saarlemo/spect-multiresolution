function [baseOptions, calibration] = mr_compare_projection_calibration( ...
        baseOptions, fullFovOptions, reference)
%MR_COMPARE_PROJECTION_CALIBRATION Calibrate OMEGA to ground truth in kBq/mL.
%
% The ground-truth volume must describe the complete activity distribution
% on the full-FOV reconstruction grid. The returned global correction
% factor is applied to every subsequent forward and backprojection.

if ~isstruct(reference) || ~isfield(reference, "enabled") || ~reference.enabled
    error("mr_compare:ProjectionCalibrationRequiresGroundTruth", ...
        "Projection-space calibration requires cfg.groundTruthFile.");
end
if ~isfield(reference, "fullVolume") || isempty(reference.fullVolume)
    error("mr_compare:ProjectionCalibrationRequiresFullVolume", ...
        "Projection-space calibration requires a full-FOV ground-truth volume. " + ...
        "An ROI-only ground truth cannot account for activity outside the comparison region.");
end

groundTruth = single(reference.fullVolume);
expectedSize = double([fullFovOptions.Nx, fullFovOptions.Ny, fullFovOptions.Nz]);
if ~isequal(size(groundTruth), expectedSize)
    error("mr_compare:ProjectionCalibrationGroundTruthSize", ...
        "Full-FOV ground truth size [%s] does not match calibration grid [%s].", ...
        num2str(size(groundTruth)), num2str(expectedSize));
end
if any(~isfinite(groundTruth(:))) || any(groundTruth(:) < 0)
    error("mr_compare:ProjectionCalibrationGroundTruthValues", ...
        "Ground truth in kBq/mL must contain only finite, nonnegative values.");
end
if ~any(groundTruth(:) > 0)
    error("mr_compare:ProjectionCalibrationEmptyGroundTruth", ...
        "Ground truth must contain positive activity concentration.");
end
if ~isfield(fullFovOptions, "corrections_during_reconstruction") ...
        || ~fullFovOptions.corrections_during_reconstruction
    error("mr_compare:ProjectionCalibrationRequiresInModelCorrections", ...
        "Projection-space calibration requires corrections_during_reconstruction=true.");
end

calibrationOptions = fullFovOptions;
calibrationOptions.global_correction_factor = 1;
projector = prepare_projector(calibrationOptions);
[measured, additive, projected, included] = project_reference(projector, groundTruth);
calibration = mr_compare_projection_calibration_gain( ...
    measured, additive, projected, included);

spacingMm = double([fullFovOptions.FOVa_x, fullFovOptions.FOVa_y, ...
    fullFovOptions.axial_fov]) ./ expectedSize;
voxelVolumeMl = prod(spacingMm) / 1000;
calibration.groundTruthVoxelVolumeMl = voxelVolumeMl;
calibration.groundTruthTotalActivityKBq = ...
    sum(double(groundTruth(:))) * voxelVolumeMl;
calibration.groundTruthTotalActivityMBq = ...
    calibration.groundTruthTotalActivityKBq / 1000;
calibration.groundTruthFile = string(reference.sourceFile);
calibration.groundTruthVariable = string(reference.variableName);

baseOptions.global_correction_factor = calibration.gain;
baseOptions.mrCompareProjectionCalibration = calibration;
end

function projector = prepare_projector(options)
projector = projectorClass(options);
[projector.param, randomProperties, scatterProperties] = ...
    loadInputData(projector.param);
projector.param = loadCorrections( ...
    projector.param, randomProperties, scatterProperties);
projector.param = parseInputData(projector.param, projector.index);
projector.param = prepass_phase( ...
    projector.param, projector.param.dz, projector.param.dx, projector.param.dy);
projector.timestep = 1;
end

function [measured, additive, projected, included] = ...
        project_reference(projector, groundTruth)
param = projector.param;
if partition_count(param) ~= 1
    error("mr_compare:ProjectionCalibrationStaticOnly", ...
        "Projection-space calibration currently requires one static measurement partition.");
end

measuredAll = flatten_static_array(param.SinM, "SinM");
additiveAll = additive_prediction(param, numel(measuredAll));
mask = projection_mask(param, numel(measuredAll));
corrVector = additional_correction(param);

subsets = double(param.subsets);
measured = zeros(0, 1);
additive = zeros(0, 1);
projected = zeros(0, 1);
included = false(0, 1);
firstIndex = 1;
image = groundTruth(:);
for subsetIndex = 1:subsets
    subsetProjection = forwardProject( ...
        projector, image, subsetIndex, corrVector);
    subsetProjection = gather_if_needed(subsetProjection);
    subsetProjection = double(subsetProjection(:));
    lastIndex = firstIndex + numel(subsetProjection) - 1;
    if lastIndex > numel(measuredAll)
        error("mr_compare:ProjectionCalibrationSubsetSize", ...
            "Forward-projection subsets contain more bins than the measurement data.");
    end

    range = firstIndex:lastIndex;
    measured = [measured; double(measuredAll(range))]; %#ok<AGROW>
    additive = [additive; double(additiveAll(range))]; %#ok<AGROW>
    projected = [projected; subsetProjection]; %#ok<AGROW>
    included = [included; mask(range)]; %#ok<AGROW>
    firstIndex = lastIndex + 1;
end
if firstIndex - 1 ~= numel(measuredAll)
    error("mr_compare:ProjectionCalibrationSubsetSize", ...
        "Forward-projection subsets cover %d bins but measurements contain %d.", ...
        firstIndex - 1, numel(measuredAll));
end
end

function count = partition_count(param)
if isfield(param, "Nt") && ~isempty(param.Nt)
    count = double(param.Nt);
elseif numel(param.partitions) > 1
    count = numel(param.partitions);
elseif isempty(param.partitions)
    count = 1;
else
    count = double(param.partitions);
end
end

function values = flatten_static_array(values, fieldName)
if iscell(values)
    if numel(values) ~= 1
        error("mr_compare:ProjectionCalibrationStaticOnly", ...
            "%s contains multiple measurement partitions.", fieldName);
    end
    values = values{1};
end
if ~isnumeric(values) && ~islogical(values)
    error("mr_compare:ProjectionCalibrationDataType", ...
        "%s must be numeric.", fieldName);
end
values = values(:);
end

function additive = additive_prediction(param, measurementCount)
additive = zeros(measurementCount, 1);
if ~uses_additive_correction(param) || ~isfield(param, "SinDelayed") ...
        || isempty(param.SinDelayed)
    return
end
values = flatten_static_array(param.SinDelayed, "SinDelayed");
if isscalar(values) && values == 0
    return
end
if numel(values) ~= measurementCount
    error("mr_compare:ProjectionCalibrationAdditiveSize", ...
        "SinDelayed contains %d values but SinM contains %d.", ...
        numel(values), measurementCount);
end
additive = double(values);
end

function tf = uses_additive_correction(param)
randomsCorrection = isfield(param, "randoms_correction") ...
    && param.randoms_correction;
scatterCorrection = isfield(param, "scatter_correction") ...
    && param.scatter_correction;
ordinaryPoisson = ~isfield(param, "ordinaryPoisson") || param.ordinaryPoisson;
reconstructTrues = isfield(param, "reconstruct_trues") ...
    && param.reconstruct_trues;
reconstructScatter = isfield(param, "reconstruct_scatter") ...
    && param.reconstruct_scatter;
tf = (randomsCorrection || scatterCorrection) && ordinaryPoisson ...
    && ~reconstructTrues && ~reconstructScatter;
end

function included = projection_mask(param, measurementCount)
included = true(measurementCount, 1);
if ~isfield(param, "useMaskFP") || ~param.useMaskFP ...
        || ~isfield(param, "maskFP") || isempty(param.maskFP)
    return
end
mask = flatten_static_array(param.maskFP, "maskFP");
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
error("mr_compare:ProjectionCalibrationMaskSize", ...
    "maskFP contains %d values but the measurement domain contains %d.", ...
    numel(mask), measurementCount);
end

function corrVector = additional_correction(param)
if ~isfield(param, "additionalCorrection") || ~param.additionalCorrection ...
        || ~isfield(param, "corrVector") || isempty(param.corrVector)
    corrVector = single(0);
    return
end
corrVector = param.corrVector;
if iscell(corrVector)
    if numel(corrVector) ~= 1
        error("mr_compare:ProjectionCalibrationStaticOnly", ...
            "corrVector contains multiple measurement partitions.");
    end
    corrVector = corrVector{1};
end
corrVector = single(corrVector);
end

function value = gather_if_needed(value)
if isa(value, "gpuArray")
    value = gather(value);
end
end
