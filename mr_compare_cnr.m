function value = mr_compare_cnr(reference, estimate, cfg)
%MR_COMPARE_CNR Contrast-to-noise ratio from signal/background ROIs.
%
% CNR is computed as abs(mean(signal) - mean(background)) / std(background)
% using estimate values. ROIs are taken from cfg.cnrSignalMask and
% cfg.cnrBackgroundMask when supplied; otherwise they are derived from
% reference-image intensity percentiles.

if nargin < 3 || isempty(cfg)
    cfg = struct();
end

reference = single(reference);
estimate = single(estimate);
if ~isequal(size(reference), size(estimate))
    estimate = imresize3(estimate, size(reference), "Method", "nearest");
end

[signalMask, backgroundMask] = cnr_masks(reference, cfg);
finiteMask = isfinite(reference) & isfinite(estimate);
signalMask = signalMask & finiteMask;
backgroundMask = backgroundMask & finiteMask & ~signalMask;

if ~any(signalMask(:)) || ~any(backgroundMask(:))
    value = NaN;
    return
end

signalValues = double(estimate(signalMask));
backgroundValues = double(estimate(backgroundMask));
noiseValue = std(backgroundValues);
if noiseValue == 0 || ~isfinite(noiseValue)
    value = NaN;
else
    value = abs(mean(signalValues) - mean(backgroundValues)) / noiseValue;
end
end

function [signalMask, backgroundMask] = cnr_masks(reference, cfg)
targetSize = size(reference);
if isfield(cfg, "cnrSignalMask") && ~isempty(cfg.cnrSignalMask)
    signalMask = normalize_mask(cfg.cnrSignalMask, targetSize);
else
    signalThreshold = prctile(finite_values(reference), cnr_percentile(cfg, "cnrSignalPercentile", 95));
    signalMask = reference >= signalThreshold;
end

if isfield(cfg, "cnrBackgroundMask") && ~isempty(cfg.cnrBackgroundMask)
    backgroundMask = normalize_mask(cfg.cnrBackgroundMask, targetSize);
else
    backgroundThreshold = prctile(finite_values(reference), cnr_percentile(cfg, "cnrBackgroundPercentile", 50));
    backgroundMask = reference <= backgroundThreshold;
end
end

function values = finite_values(volume)
values = double(volume(:));
values = values(isfinite(values));
if isempty(values)
    values = NaN;
end
end

function value = cnr_percentile(cfg, fieldName, defaultValue)
if isfield(cfg, fieldName) && ~isempty(cfg.(fieldName))
    value = double(cfg.(fieldName));
else
    value = defaultValue;
end
end

function mask = normalize_mask(mask, targetSize)
targetSize = double(targetSize);
if isequal(size(mask), targetSize)
    mask = logical(mask);
elseif numel(mask) == prod(targetSize)
    mask = reshape(logical(mask), targetSize);
else
    mask = imresize3(single(mask), targetSize, "Method", "nearest") > 0;
end
end
