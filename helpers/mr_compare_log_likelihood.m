function rec = mr_compare_log_likelihood(forwardProjection, opt, modelName, iteration, factor, metrics)
%MR_COMPARE_LOG_LIKELIHOOD Compute measurement-domain Poisson log-likelihood.

if nargin < 6 || isempty(metrics)
    metrics = "log_likelihood";
end
metrics = string(metrics);

rec = struct();
rec.referenceType = "measurements";
rec.model = string(modelName);
rec.iteration = double(iteration);
rec.voxelFactor = double(factor);

logLikelihood = compute_log_likelihood(forwardProjection, opt, iteration);
for metric = metrics(:)'
    switch lower(string(metric))
        case "log_likelihood"
            rec.log_likelihood = logLikelihood;
    end
end
end

function value = compute_log_likelihood(forwardProjection, opt, iteration)
param = struct_or_object_value(opt, "param");
if isempty(param)
    param = opt;
end

if isempty(forwardProjection)
    error("mr_compare:MissingForwardProjection", ...
        "log_likelihood requires OMEGA storeFP output, but the returned forward projection is empty.");
end
if ~is_implementation2_forward_projection(forwardProjection, param)
    error("mr_compare:LogLikelihoodRequiresImplementation2", ...
        "log_likelihood requires implementation-2 storeFP cells. Returned implementation=%s, input implementation=%s, fp class=%s.", ...
        implementation_text(param, "implementation"), ...
        implementation_text(param, "mrCompareInputImplementation"), ...
        string(class(forwardProjection)));
end

subsets = 1;
if isfield(param, "subsets") && ~isempty(param.subsets)
    subsets = double(param.subsets(1));
end
pituus = measurement_offsets(opt, param, subsets, forwardProjection);
sinogram = measurement_data(param);

value = 0;
for subsetIndex = 1:subsets
    % Implementation 2 returns FP cells in iteration-major subset order.
    % opt.param.SinM has already been reordered by parseInputData, so these
    % pituus blocks match the stored FP cells without undoing options.index.
    lambda = double(forward_projection_subset(forwardProjection, iteration, subsetIndex, subsets));
    measured = double(split_measurement(param, sinogram, pituus, subsetIndex));
    additive = additive_prediction(param, pituus, subsetIndex, numel(lambda));
    lambda = lambda + additive;
    if numel(measured) ~= numel(lambda)
        error("mr_compare:LogLikelihoodSizeMismatch", ...
            "Forward projection length (%d) does not match measurement length (%d) for iteration %d subset %d.", ...
            numel(lambda), numel(measured), iteration, subsetIndex);
    end

    valid = isfinite(measured) & isfinite(lambda);
    measured = measured(valid);
    lambda = max(lambda(valid), realmin("double"));
    % Drop the constant -gammaln(y + 1) term; it is identical for every method.
    value = value + sum(measured .* log(lambda) - lambda);
end
end

function tf = is_implementation2_forward_projection(forwardProjection, param)
tf = iscell(forwardProjection);
if has_scalar_value(param, "implementation", 2)
    tf = true;
end
if has_scalar_value(param, "mrCompareInputImplementation", 2)
    tf = true;
end
end

function tf = has_scalar_value(param, fieldName, expected)
tf = false;
value = struct_or_object_value(param, fieldName);
if isempty(value)
    return
end
value = double(value);
tf = isscalar(value) && value == expected;
end

function text = implementation_text(param, fieldName)
value = struct_or_object_value(param, fieldName);
if isempty(value)
    text = "<missing>";
    return
end
value = double(value);
if isscalar(value)
    text = string(value);
else
    text = "[" + strjoin(string(value(:).'), " ") + "]";
end
end

function pituus = measurement_offsets(opt, param, subsets, forwardProjection)
optNMeas = struct_or_object_value(opt, "nMeas");
paramNMeas = struct_or_object_value(param, "nMeas");
if numel(optNMeas) >= subsets + 1
    pituus = double(optNMeas(1:subsets + 1));
elseif numel(paramNMeas) >= subsets + 1
    pituus = double(paramNMeas(1:subsets + 1));
else
    pituus = infer_measurement_offsets_from_fp(forwardProjection, param, subsets);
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

function pituus = infer_measurement_offsets_from_fp(forwardProjection, param, subsets)
if ~iscell(forwardProjection) || numel(forwardProjection) < subsets
    error("mr_compare:MissingMeasurementOffsets", ...
        "log_likelihood could not find opt.nMeas and could not infer subset lengths from storeFP.");
end

unit = measurement_offset_unit(param);
subsetLengths = zeros(subsets, 1);
for subsetIndex = 1:subsets
    fp = forwardProjection{subsetIndex};
    if isempty(fp)
        error("mr_compare:MissingMeasurementOffsets", ...
            "log_likelihood could not infer subset length because storeFP{%d} is empty.", subsetIndex);
    end
    subsetLength = double(numel(fp)) / unit;
    if abs(subsetLength - round(subsetLength)) > 1e-6
        error("mr_compare:MissingMeasurementOffsets", ...
            "storeFP{%d} length (%d) is not divisible by the expected measurement block unit (%g).", ...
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
        "log_likelihood requires param.SinM measurements in the returned options.");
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

function fp = forward_projection_subset(forwardProjection, iteration, subsetIndex, subsets)
if iscell(forwardProjection)
    cellIndex = (double(iteration) - 1) * subsets + subsetIndex;
    if cellIndex < 1 || cellIndex > numel(forwardProjection)
        error("mr_compare:MissingForwardProjectionIteration", ...
            "No stored forward projection for iteration %d subset %d.", iteration, subsetIndex);
    end
    fp = forwardProjection{cellIndex};
else
    if ndims(forwardProjection) < 4
        error("mr_compare:UnsupportedForwardProjectionFormat", ...
            "Unsupported numeric storeFP output for log_likelihood.");
    end
    fp = forwardProjection(:, :, :, iteration);
end
if isempty(fp)
    error("mr_compare:EmptyForwardProjectionCell", ...
        "Stored forward projection is empty for iteration %d subset %d.", iteration, subsetIndex);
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
scatterCorrection = isfield(param, "scatter_correction") && param.scatter_correction;
correctionsDuringReconstruction = ~isfield(param, "corrections_during_reconstruction") ...
    || param.corrections_during_reconstruction;
reconstructTrues = isfield(param, "reconstruct_trues") && param.reconstruct_trues;
reconstructScatter = isfield(param, "reconstruct_scatter") && param.reconstruct_scatter;
tf = (randomsCorrection || scatterCorrection) && correctionsDuringReconstruction ...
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
