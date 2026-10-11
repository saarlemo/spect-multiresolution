function rec = mr_compare_log_likelihood(subsetProjections, opt, modelName, iteration, factor, metrics)
%MR_COMPARE_LOG_LIKELIHOOD Score subset projections from one fixed image.

if nargin < 6 || isempty(metrics)
    metrics = "log_likelihood";
end
metrics = string(metrics);

rec = struct();
rec.referenceType = "measurements";
rec.model = string(modelName);
rec.iteration = double(iteration);
rec.voxelFactor = double(factor);

logLikelihood = compute_log_likelihood(subsetProjections, opt);
for metric = metrics(:)'
    switch lower(string(metric))
        case "log_likelihood"
            rec.log_likelihood = logLikelihood;
    end
end
end

function value = compute_log_likelihood(subsetProjections, opt)
param = struct_or_object_value(opt, "param");
if isempty(param)
    param = opt;
end

if ~iscell(subsetProjections) || isempty(subsetProjections)
    error("mr_compare:MissingForwardProjection", ...
        "log_likelihood requires one freshly computed forward projection per subset from the same saved image.");
end

subsets = 1;
if isfield(param, "subsets") && ~isempty(param.subsets)
    subsets = double(param.subsets(1));
end
pituus = measurement_offsets(opt, param, subsets, subsetProjections);
sinogram = measurement_data(param);
included = mr_compare_projection_mask(param, numel(sinogram));
isTof = isfield(param, "TOF") && param.TOF;
if isTof
    if ~isfield(param, "TOF_bins") || isempty(param.TOF_bins)
        error("mr_compare:MissingTofBins", ...
            "TOF log_likelihood requires param.TOF_bins.");
    end
    included = reshape(included, numel(included) / double(param.TOF_bins), double(param.TOF_bins));
elseif isfield(param, "projector_type") && param.projector_type == 6
    included = reshape(included, param.nRowsD, param.nColsD, []);
end

value = 0;
for subsetIndex = 1:subsets
    % Each subset projection was recomputed from the same saved image.
    % The measurement arrays use the subset ordering established by
    % parseInputData, so these contiguous offsets match each projector call.
    lambda = double(forward_projection_subset(subsetProjections, subsetIndex, subsets));
    measured = double(split_measurement(param, sinogram, pituus, subsetIndex));
    additive = additive_prediction(param, pituus, subsetIndex, numel(lambda));
    lambda = lambda + additive;
    if numel(measured) ~= numel(lambda)
        error("mr_compare:LogLikelihoodSizeMismatch", ...
            "Forward projection length (%d) does not match measurement length (%d) for subset %d.", ...
            numel(lambda), numel(measured), subsetIndex);
    end

    firstMaskIndex = pituus(subsetIndex) * measurement_stride(param) + 1;
    lastMaskIndex = pituus(subsetIndex + 1) * measurement_stride(param);
    if isTof
        subsetIncluded = included(firstMaskIndex:lastMaskIndex, :);
    elseif isfield(param, "projector_type") && param.projector_type == 6
        subsetIncluded = included(:, :, firstMaskIndex:lastMaskIndex);
    else
        subsetIncluded = included(firstMaskIndex:lastMaskIndex);
    end
    subsetIncluded = subsetIncluded(:);
    if numel(subsetIncluded) ~= numel(lambda)
        error("mr_compare:ProjectionMaskSizeMismatch", ...
            "Projection mask length (%d) does not match subset projection length (%d).", ...
            numel(subsetIncluded), numel(lambda));
    end
    valid = isfinite(measured) & isfinite(lambda) & subsetIncluded;
    measured = measured(valid);
    lambda = max(lambda(valid), realmin("double"));
    % Drop the constant -gammaln(y + 1) term; it is identical for every method.
    value = value + sum(measured .* log(lambda) - lambda);
end
end

function pituus = measurement_offsets(opt, param, subsets, subsetProjections)
optNMeas = struct_or_object_value(opt, "nMeas");
paramNMeas = struct_or_object_value(param, "nMeas");
if numel(optNMeas) >= subsets + 1
    pituus = double(optNMeas(1:subsets + 1));
elseif numel(paramNMeas) >= subsets + 1
    pituus = double(paramNMeas(1:subsets + 1));
else
    pituus = infer_measurement_offsets_from_fp(subsetProjections, param, subsets);
end
end

function value = struct_or_object_value(obj, fieldName)
value = [];
if isstruct(obj) && isfield(obj, fieldName)
    value = obj.(fieldName);
elseif isobject(obj) && isprop(obj, fieldName)
    value = obj.(fieldName);
end
end

function pituus = infer_measurement_offsets_from_fp(subsetProjections, param, subsets)
if ~iscell(subsetProjections) || numel(subsetProjections) < subsets
    error("mr_compare:MissingMeasurementOffsets", ...
        "log_likelihood could not find opt.nMeas and could not infer subset lengths from fresh projections.");
end

unit = measurement_offset_unit(param);
subsetLengths = zeros(subsets, 1);
for subsetIndex = 1:subsets
    fp = subsetProjections{subsetIndex};
    if isempty(fp)
        error("mr_compare:MissingMeasurementOffsets", ...
            "log_likelihood could not infer subset length because subset projection %d is empty.", subsetIndex);
    end
    subsetLength = double(numel(fp)) / unit;
    if abs(subsetLength - round(subsetLength)) > 1e-6
        error("mr_compare:MissingMeasurementOffsets", ...
            "Subset projection %d length (%d) is not divisible by the expected measurement block unit (%g).", ...
            subsetIndex, numel(fp), unit);
    end
    subsetLengths(subsetIndex) = round(subsetLength);
end
pituus = [0; cumsum(subsetLengths)];
end

function sinogram = measurement_data(param)
sinogram = struct_or_object_value(param, "SinM");
if isempty(sinogram)
    error("mr_compare:MissingMeasurements", ...
        "log_likelihood requires param.SinM measurements in the projector options.");
end
if iscell(sinogram)
    sinogram = cell2mat(sinogram(:));
end
end

function measured = split_measurement(param, sinogram, pituus, subsetIndex)
kerroin = measurement_stride(param);
firstIndex = pituus(subsetIndex) * kerroin + 1;
lastIndex = pituus(subsetIndex + 1) * kerroin;
if isfield(param, "TOF") && param.TOF
    if ~isfield(param, "TOF_bins") || isempty(param.TOF_bins)
        error("mr_compare:MissingTofBins", ...
            "TOF log_likelihood requires param.TOF_bins.");
    end
    tofBins = double(param.TOF_bins);
    sinogram = reshape(sinogram, numel(sinogram) / tofBins, tofBins);
    measured = sinogram(firstIndex:lastIndex, :);
else
    if isfield(param, "projector_type") && param.projector_type == 6
        sinogram = reshape(sinogram, param.nRowsD, param.nColsD, []);
        measured = sinogram(:, :, firstIndex:lastIndex);
    else
        measured = sinogram(firstIndex:lastIndex);
    end
end
measured = measured(:);
end

function fp = forward_projection_subset(subsetProjections, subsetIndex, subsets)
if subsetIndex < 1 || subsetIndex > numel(subsetProjections) || numel(subsetProjections) < subsets
    error("mr_compare:MissingForwardProjectionSubset", ...
        "No freshly computed full-data projection for subset %d (expected %d subsets).", ...
        subsetIndex, subsets);
end
fp = subsetProjections{subsetIndex};
if isempty(fp)
    error("mr_compare:EmptyForwardProjectionCell", ...
        "Freshly computed forward projection is empty for subset %d.", subsetIndex);
end
fp = fp(:);
end

function additive = additive_prediction(param, pituus, subsetIndex, targetLength)
additive = zeros(targetLength, 1);
if ~uses_additive_correction(param)
    return
end
if ~isfield(param, "SinDelayed") || isempty(param.SinDelayed)
    return
end
delayed = param.SinDelayed;
if iscell(delayed)
    delayed = cell2mat(delayed(:));
end
if isscalar(delayed) && delayed == 0
    return
end

kerroin = measurement_stride(param);
firstIndex = pituus(subsetIndex) * kerroin + 1;
lastIndex = pituus(subsetIndex + 1) * kerroin;
if lastIndex > numel(delayed)
    error("mr_compare:AdditiveCorrectionSizeMismatch", ...
        "SinDelayed is too short for log_likelihood subset %d.", subsetIndex);
end
additive = double(delayed(firstIndex:lastIndex));
additive = additive(:);

if isfield(param, "TOF") && param.TOF && numel(additive) ~= targetLength
    if mod(targetLength, numel(additive)) ~= 0
        error("mr_compare:AdditiveCorrectionTofSizeMismatch", ...
            "Cannot tile additive correction of length %d to forward projection length %d.", ...
            numel(additive), targetLength);
    end
    additive = repmat(additive, targetLength / numel(additive), 1);
end
if numel(additive) ~= targetLength
    error("mr_compare:AdditiveCorrectionSizeMismatch", ...
        "Additive correction length (%d) does not match forward projection length (%d).", ...
        numel(additive), targetLength);
end
end

function tf = uses_additive_correction(param)
randomsCorrection = isfield(param, "randoms_correction") && param.randoms_correction;
scatterCorrection = isfield(param, "scatter_correction") && param.scatter_correction ...
    && isfield(param, "subtract_scatter") && param.subtract_scatter;
ordinaryPoisson = ~isfield(param, "ordinaryPoisson") || param.ordinaryPoisson;
correctionsDuringReconstruction = ~isfield(param, "corrections_during_reconstruction") ...
    || param.corrections_during_reconstruction;
reconstructTrues = isfield(param, "reconstruct_trues") && param.reconstruct_trues;
reconstructScatter = isfield(param, "reconstruct_scatter") && param.reconstruct_scatter;
tf = (randomsCorrection || scatterCorrection) && ordinaryPoisson && correctionsDuringReconstruction ...
    && ~reconstructTrues && ~reconstructScatter;
end

function unit = measurement_offset_unit(param)
tofBins = 1;
if isfield(param, "TOF") && param.TOF
    if isfield(param, "TOF_bins") && ~isempty(param.TOF_bins)
        tofBins = double(param.TOF_bins);
    end
end
if isfield(param, "projector_type") && param.projector_type == 6
    unit = double(param.nRowsD) * double(param.nColsD) * tofBins;
else
    unit = measurement_stride(param) * tofBins;
end
end

function kerroin = measurement_stride(param)
hasFullProjectionSubsets = isfield(param, "subset_type") && param.subset_type >= 8;
hasOneSubset = isfield(param, "subsets") && param.subsets == 1;
isListmode = isfield(param, "listmode") && param.listmode;
isType6 = isfield(param, "projector_type") && param.projector_type == 6;
if (hasFullProjectionSubsets || hasOneSubset) && ~isListmode && ~isType6
    kerroin = double(param.nRowsD) * double(param.nColsD);
else
    kerroin = 1;
end
end
