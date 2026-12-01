function rec = mr_compare_metrics(reference, estimate, modelName, iteration, factor, metrics, referenceType, cfg)
%MR_COMPARE_METRICS Compute scalar image quality metrics.

if nargin < 7 || isempty(referenceType)
    referenceType = "reference";
end
if nargin < 8 || isempty(cfg)
    cfg = struct();
end
metrics = string(metrics);

reference = single(reference);
estimate = single(estimate);
if ~isequal(size(reference), size(estimate))
    estimate = imresize3(estimate, size(reference), "Method", "nearest");
end

rec = struct();
rec.referenceType = string(referenceType);
rec.model = string(modelName);
rec.iteration = double(iteration);
rec.voxelFactor = double(factor);

for metric = metrics(:)'
    switch lower(string(metric))
        case {"ms_ssim", "ssim"}
            phantomMask = metric_mask(cfg, "phantomMask", size(reference));
            if isfield(cfg, "msSsimDynamicRange")
                rec.ms_ssim = mr_compare_masked_ms_ssim(reference, estimate, phantomMask, cfg.msSsimDynamicRange);
            else
                rec.ms_ssim = mr_compare_masked_ms_ssim(reference, estimate, phantomMask);
            end
        case "cnr_wall_cavity"
            if ~isfield(cfg, "cnrHotSignalMask") || ~isfield(cfg, "cnrColdSignalMask")
                error("mr_compare:XcatLvMaskRequired", "Wall-to-cavity CNR requires both LV masks.");
            end
            wall = normalize_mask(cfg.cnrHotSignalMask, size(reference));
            cavity = normalize_mask(cfg.cnrColdSignalMask, size(reference));
            finiteMask = isfinite(reference) & isfinite(estimate);
            rec.cnr_wall_cavity = calculate_cnr(estimate, wall & finiteMask, ...
                double(estimate(cavity & finiteMask)));
        case {"cnr", "cnr_hot", "cnr_cold"}
            [rec.cnr_hot, rec.cnr_cold] = mr_compare_cnr(reference, estimate, cfg);
    end
end
end

function mask = metric_mask(cfg, fieldName, targetSize)
if isfield(cfg, fieldName) && ~isempty(cfg.(fieldName))
    mask = cfg.(fieldName);
    if ~isequal(size(mask), targetSize)
        if numel(mask) == prod(targetSize)
            mask = reshape(mask, targetSize);
        else
            mask = imresize3(single(mask), targetSize, "Method", "nearest") > 0;
        end
    else
        mask = logical(mask);
    end
else
    error("mr_compare:PhantomMaskRequired", "MS-SSIM requires a phantom mask.");
end
end

function [hotValue, coldValue] = mr_compare_cnr(reference, estimate, cfg)
%MR_COMPARE_CNR Contrast-to-noise ratios for hot and cold spheres.
%
% Each CNR is abs(mean(sphere) - mean(phantom background)) / std(phantom
% background), using estimate values. Outside-phantom voxels are excluded.

if nargin < 3 || isempty(cfg)
    cfg = struct();
end

reference = single(reference);
estimate = single(estimate);
if ~isequal(size(reference), size(estimate))
    estimate = imresize3(estimate, size(reference), "Method", "nearest");
end

if ~isfield(cfg, "cnrHotSignalMask") || isempty(cfg.cnrHotSignalMask) ...
        || ~isfield(cfg, "cnrBackgroundMask") || isempty(cfg.cnrBackgroundMask)
    warning("mr_compare:CnrMasksRequired", ...
        "CNR requires cfg.cnrHotSignalMask and cfg.cnrBackgroundMask; returning NaN.");
    hotValue = NaN;
    coldValue = NaN;
    return
end
targetSize = size(reference);
hotSignalMask = normalize_mask(cfg.cnrHotSignalMask, targetSize);
if isfield(cfg, "cnrColdSignalMask") && ~isempty(cfg.cnrColdSignalMask)
    coldSignalMask = normalize_mask(cfg.cnrColdSignalMask, targetSize);
else
    coldSignalMask = false(targetSize);
end
backgroundMask = normalize_mask(cfg.cnrBackgroundMask, targetSize);
finiteMask = isfinite(reference) & isfinite(estimate);
hotSignalMask = hotSignalMask & finiteMask;
coldSignalMask = coldSignalMask & finiteMask;
backgroundMask = backgroundMask & finiteMask;

backgroundValues = double(estimate(backgroundMask));
hotValue = calculate_cnr(estimate, hotSignalMask, backgroundValues);
coldValue = calculate_cnr(estimate, coldSignalMask, backgroundValues);
end

function value = calculate_cnr(estimate, signalMask, backgroundValues)
if ~any(signalMask(:)) || isempty(backgroundValues)
    value = NaN;
    return
end
noiseValue = std(backgroundValues);
if noiseValue == 0 || ~isfinite(noiseValue)
    value = NaN;
else
    value = abs(mean(double(estimate(signalMask))) - mean(backgroundValues)) / noiseValue;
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
