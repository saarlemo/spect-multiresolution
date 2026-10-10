function value = mr_compare_signal_cv(reference, estimate, cfg)
%MR_COMPARE_SIGNAL_CV Coefficient of variation inside the signal ROI.
%
% The metric is std(signal) / abs(mean(signal)) using estimate values and
% MATLAB's sample standard deviation. The ROI is cfg.cnrSignalMask, the same
% label-1 region used by the CNR metric.

if nargin < 3 || isempty(cfg)
    cfg = struct();
end

reference = single(reference);
estimate = single(estimate);
if ~isequal(size(reference), size(estimate))
    estimate = imresize3(estimate, size(reference), "Method", "nearest");
end

if ~isfield(cfg, "cnrSignalMask") || isempty(cfg.cnrSignalMask)
    warning("mr_compare:SignalCvMaskRequired", ...
        "Signal CV requires cfg.cnrSignalMask in the compared volume space; returning NaN.");
    value = NaN;
    return
end

targetSize = size(reference);
signalMask = normalize_mask(cfg.cnrSignalMask, targetSize);
signalMask = signalMask & isfinite(reference) & isfinite(estimate);
if ~any(signalMask(:))
    value = NaN;
    return
end

signalValues = double(estimate(signalMask));
meanValue = mean(signalValues);
if ~isfinite(meanValue) || meanValue == 0
    value = NaN;
else
    value = std(signalValues) / abs(meanValue);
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
