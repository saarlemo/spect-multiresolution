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
