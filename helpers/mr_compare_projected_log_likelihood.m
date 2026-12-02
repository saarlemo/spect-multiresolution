function rec = mr_compare_projected_log_likelihood(projector, image, modelName, iteration, factor, metrics, sourceOptions)
%MR_COMPARE_PROJECTED_LOG_LIKELIHOOD Score one saved image against all subsets.
%
% Every subset projection is evaluated from the same saved checkpoint. For
% multiresolution images, IMAGE is a cell containing all resolution slabs.

if nargin < 6 || isempty(metrics)
    metrics = "log_likelihood";
end
if nargin < 7
    sourceOptions = struct();
end
if ~isobject(projector) || ~ismethod(projector, "forwardProject")
    error("mr_compare:InvalidProjector", ...
        "Full-data log_likelihood requires an initialized projectorClass object.");
end

param = projector.param;
if has_multiple_partitions(param)
    error("mr_compare:DynamicProjectionMetricUnsupported", ...
        "Full-data log_likelihood currently supports one static measurement partition.");
end
if isfield(param, "SinM") && iscell(param.SinM) && numel(param.SinM) > 1
    error("mr_compare:DynamicProjectionMetricUnsupported", ...
        "Full-data log_likelihood currently supports one static measurement partition.");
end
if ~isfield(param, "subsets") || isempty(param.subsets)
    subsets = 1;
else
    subsets = double(param.subsets(1));
end

if iscell(image)
    expectedVolumes = 1;
    if isfield(param, "nMultiVolumes") && ~isempty(param.nMultiVolumes)
        expectedVolumes = double(param.nMultiVolumes) + 1;
    end
    if numel(image) ~= expectedVolumes
        error("mr_compare:MultiResolutionImageCount", ...
            "Saved multiresolution image has %d slabs; projector expects %d.", ...
            numel(image), expectedVolumes);
    end
    modelImage = cell(size(image));
    for ii = 1:numel(image)
        modelImage{ii} = single(image{ii}(:));
    end
else
    if isfield(param, "nMultiVolumes") && double(param.nMultiVolumes) > 0
        error("mr_compare:MissingMultiResolutionImageSlabs", ...
            "The multiresolution projector requires every saved resolution slab for a full-data likelihood.");
    end
    modelImage = single(image(:));
end

corrVector = additional_correction(param);
subsetProjections = cell(subsets, 1);
for subsetIndex = 1:subsets
    projection = forwardProject(projector, modelImage, subsetIndex, corrVector);
    if isa(projection, "gpuArray")
        projection = gather(projection);
    end
    subsetProjections{subsetIndex} = projection(:);
end

metricParam = projector.param;
metricParam = attach_subset_ordered_additive(metricParam, projector, sourceOptions);
metricParam = expand_projection_mask(metricParam);
metricOptions = struct("param", metricParam, "nMeas", projector.nMeas);
rec = mr_compare_log_likelihood( ...
    subsetProjections, metricOptions, modelName, iteration, factor, metrics);
end

function corrVector = additional_correction(param)
corrVector = [];
if ~isfield(param, "additionalCorrection") || ~param.additionalCorrection ...
        || ~isfield(param, "corrVector") || isempty(param.corrVector)
    return
end
corrVector = param.corrVector;
if iscell(corrVector)
    if numel(corrVector) ~= 1
        error("mr_compare:DynamicProjectionMetricUnsupported", ...
            "Full-data log_likelihood currently supports one static measurement partition.");
    end
    corrVector = corrVector{1};
end
end

function param = attach_subset_ordered_additive(param, projector, sourceOptions)
if ~uses_additive_correction(param)
    return
end

additive = [];
if isfield(param, "SinDelayed")
    additive = param.SinDelayed;
end
sourceAdditive = [];
if isfield(sourceOptions, "SinDelayed")
    sourceAdditive = sourceOptions.SinDelayed;
end
if iscell(sourceAdditive)
    if numel(sourceAdditive) ~= 1
        error("mr_compare:DynamicProjectionMetricUnsupported", ...
            "Full-data log_likelihood currently supports one static measurement partition.");
    end
    sourceAdditive = sourceAdditive{1};
end
if isempty(additive) || (isscalar(additive) && additive == 0 ...
        && ~isempty(sourceAdditive) && numel(sourceAdditive) > 1)
    additive = sourceAdditive;
    needsSubsetOrdering = true;
else
    % reconstructions_main has already passed this array through
    % parseInputData when it remains on the returned projector.
    needsSubsetOrdering = false;
end
if isempty(additive)
    error("mr_compare:MissingAdditiveCorrection", ...
        "The reconstruction used an additive correction, but SinDelayed is unavailable for its full-data likelihood.");
end
if iscell(additive)
    if numel(additive) ~= 1
        error("mr_compare:DynamicProjectionMetricUnsupported", ...
            "Full-data log_likelihood currently supports one static measurement partition.");
    end
    additive = additive{1};
end

if needsSubsetOrdering && ~(isscalar(additive) && additive == 0)
    additive = reorder_measurement_array(additive, param, projector.index, false);
end
param.SinDelayed = additive;
end

function param = expand_projection_mask(param)
if ~isfield(param, "useMaskFP") || ~param.useMaskFP ...
        || ~isfield(param, "maskFP") || isempty(param.maskFP)
    return
end

measurementCount = numel(param.SinM);
if iscell(param.SinM)
    if numel(param.SinM) ~= 1
        error("mr_compare:DynamicProjectionMetricUnsupported", ...
            "Full-data log_likelihood currently supports one static measurement partition.");
    end
    measurementCount = numel(param.SinM{1});
end
included = mr_compare_projection_mask(param, measurementCount);
% parseInputData already orders full-stack masks when OMEGA requires it.
% Detector-plane and detector-head masks are intentionally kept in their
% native layout by OMEGA, so only expand them to the SinM bin count here.
param.maskFP = included;
end

function values = reorder_measurement_array(values, param, index, hasTofBins)
if iscell(index)
    if numel(index) ~= 1
        error("mr_compare:DynamicProjectionMetricUnsupported", ...
            "Full-data log_likelihood currently supports one static measurement partition.");
    end
    index = index{1};
end
if ~isfield(param, "subsets") || param.subsets <= 1 ...
        || ~isfield(param, "subset_type") || param.subset_type <= 0
    values = values(:);
    return
end

if param.subset_type >= 8 && ~param.listmode
    if hasTofBins
        values = reshape(values, param.nRowsD, param.nColsD, [], param.TOF_bins);
        values = values(:, :, index, :);
    else
        values = reshape(values, param.nRowsD, param.nColsD, []);
        values = values(:, :, index);
    end
elseif hasTofBins
    values = reshape(values, [], param.TOF_bins);
    values = values(index, :);
else
    values = values(index);
end
values = values(:);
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

function tf = has_multiple_partitions(param)
tf = isfield(param, "Nt") && ~isempty(param.Nt) && double(param.Nt(1)) > 1;
if tf
    return
end
if isfield(param, "partitions") && ~isempty(param.partitions)
    tf = numel(param.partitions) > 1 || double(param.partitions(1)) > 1;
end
end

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
predictionFloor = 1e-5;
if isfield(param, "epps") && ~isempty(param.epps)
    predictionFloor = double(param.epps);
    validateattributes(predictionFloor, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
end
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
    % Stabilize the Poisson score near zero at OMEGA's numerical floor.
    lambda = max(lambda(valid), predictionFloor);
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
if ~likelihood_uses_additive_correction(param)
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

function tf = likelihood_uses_additive_correction(param)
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
