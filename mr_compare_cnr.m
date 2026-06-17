function value = mr_compare_cnr(reference, estimate, cfg)
%MR_COMPARE_CNR Contrast-to-noise ratio from signal/background ROIs.
%
% CNR is computed as abs(mean(signal) - mean(background)) / std(background)
% using estimate values. Because this suite usually compares cropped
% high-resolution regions, both cfg.cnrSignalMask and cfg.cnrBackgroundMask
% must be supplied in the compared volume space.

if nargin < 3 || isempty(cfg)
    cfg = struct();
end

reference = single(reference);
estimate = single(estimate);
if ~isequal(size(reference), size(estimate))
    estimate = imresize3(estimate, size(reference), "Method", "nearest");
end

if ~isfield(cfg, "cnrSignalMask") || isempty(cfg.cnrSignalMask) ...
        || ~isfield(cfg, "cnrBackgroundMask") || isempty(cfg.cnrBackgroundMask)
    warning("mr_compare:CnrMasksRequired", ...
        "CNR requires cfg.cnrSignalMask and cfg.cnrBackgroundMask in the compared volume space; returning NaN.");
    value = NaN;
    return
end

targetSize = size(reference);
signalMask = normalize_mask(cfg.cnrSignalMask, targetSize);
backgroundMask = normalize_mask(cfg.cnrBackgroundMask, targetSize);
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
