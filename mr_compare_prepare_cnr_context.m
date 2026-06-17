function [context, safeOptions] = mr_compare_prepare_cnr_context(options, cfg, metrics)
%MR_COMPARE_PREPARE_CNR_CONTEXT Build full-FOV masks for CNR metrics.

metrics = string(metrics(:)');
safeOptions = mr_compare_disable_maskbp(options);
context = struct( ...
    "enabled", false, ...
    "metrics", metrics, ...
    "source", "none", ...
    "signalMask", [], ...
    "backgroundMask", [], ...
    "metricConfig", struct());

if isempty(metrics) || ~any(lower(metrics) == "cnr")
    return
end

targetSize = full_fov_size(options);
try
    [signalMask, backgroundMask, source] = cnr_masks(options, cfg, targetSize);
catch ME
    warning("mr_compare:CnrMaskUnavailable", ...
        "Skipping CNR because a full-FOV signal/background mask could not be prepared: %s", ...
        ME.message);
    return
end

if isempty(signalMask) || isempty(backgroundMask) || ~any(signalMask(:)) || ~any(backgroundMask(:))
    warning("mr_compare:CnrMaskUnavailable", ...
        "Skipping CNR because the full-FOV signal/background masks are empty.");
    return
end

context.enabled = true;
context.source = source;
context.signalMask = signalMask;
context.backgroundMask = backgroundMask;
context.metricConfig = struct( ...
    "cnrSignalMask", signalMask, ...
    "cnrBackgroundMask", backgroundMask);
end

function [signalMask, backgroundMask, source] = cnr_masks(options, cfg, targetSize)
if isfield(cfg, "cnrSignalMask") && ~isempty(cfg.cnrSignalMask) ...
        && isfield(cfg, "cnrBackgroundMask") && ~isempty(cfg.cnrBackgroundMask)
    signalMask = normalize_mask(cfg.cnrSignalMask, targetSize);
    backgroundMask = normalize_mask(cfg.cnrBackgroundMask, targetSize);
    source = "cfg.cnrSignalMask/cfg.cnrBackgroundMask";
    return
end

if isfield(cfg, "cnrMask") && ~isempty(cfg.cnrMask)
    signalMask = normalize_mask(cfg.cnrMask, targetSize);
    backgroundMask = ~signalMask;
    source = "cfg.cnrMask";
    return
end

if isfield(cfg, "cnrUseMaskBP") && ~logical(cfg.cnrUseMaskBP)
    signalMask = [];
    backgroundMask = [];
    source = "none";
    return
end

[signalMask, source] = maskbp_signal_mask(options, targetSize);
backgroundMask = ~signalMask;
end

function [signalMask, source] = maskbp_signal_mask(options, targetSize)
maskOptions = options;
maskOptions.useMaskBP = true;
source = "";

if has_maskbp(maskOptions)
    source = "options.maskBP";
else
    setupError = [];
    if exist("set_veriton_maskbp_from_attenuation", "file") == 2
        try
            maskOptions = set_veriton_maskbp_from_attenuation(maskOptions);
            source = "set_veriton_maskbp_from_attenuation";
        catch ME
            setupError = ME;
        end
    end

    if ~has_maskbp(maskOptions) && exist("loadVeritonData", "file") == 2 ...
            && isfield(maskOptions, "fpath") && ~isempty(maskOptions.fpath)
        try
            maskOptions = loadVeritonData(maskOptions);
            source = "loadVeritonData/useMaskBP";
        catch ME
            if isempty(setupError)
                setupError = ME;
            end
        end
    end

    if ~has_maskbp(maskOptions)
        if isempty(setupError)
            error("No maskBP was present and no maskBP loader was available.");
        end
        error("%s", setupError.message);
    end
end

signalMask = normalize_mask(maskOptions.maskBP, targetSize);
end

function tf = has_maskbp(options)
tf = isfield(options, "maskBP") && ~isempty(options.maskBP) && numel(options.maskBP) > 1;
end

function targetSize = full_fov_size(options)
if all(isfield(options, ["eFOVSize" "FOVxOrig" "FOVyOrig" "axialFOVOrig" "NxOrig" "NyOrig" "NzOrig"]))
    voxelSize = [ ...
        double(options.FOVxOrig) / double(options.NxOrig), ...
        double(options.FOVyOrig) / double(options.NyOrig), ...
        double(options.axialFOVOrig) / double(options.NzOrig)];
    targetSize = round(double(options.eFOVSize) ./ voxelSize);
else
    targetSize = double([options.Nx, options.Ny, options.Nz]);
end
targetSize = max(round(targetSize(:)'), 1);
end

function mask = normalize_mask(mask, targetSize)
targetSize = double(targetSize(:)');
mask = logical(mask);
if isequal(size(mask), targetSize)
    return
end
if numel(mask) == prod(targetSize)
    mask = reshape(mask, targetSize);
    return
end
if numel(mask) == prod(targetSize(1:2))
    mask = reshape(mask, targetSize(1), targetSize(2));
end
if ismatrix(mask) && isequal(size(mask), targetSize(1:2))
    mask = repmat(mask, 1, 1, targetSize(3));
    return
end
if ndims(mask) == 3 && size(mask, 3) == 1 && isequal(size(mask, 1), targetSize(1)) ...
        && isequal(size(mask, 2), targetSize(2))
    mask = repmat(mask, 1, 1, targetSize(3));
    return
end
mask = imresize3(single(mask), targetSize, "Method", "nearest") > 0;
end
