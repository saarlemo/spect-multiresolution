function options = mr_compare_make_truncated_options(baseOptions, cfg, highRegion)
%MR_COMPARE_MAKE_TRUNCATED_OPTIONS Conventional truncated high-res model.

options = baseOptions;
options.useEFOV = false;
options.useMultiResolutionVolumes = false;
options.storeMultiResolution = false;
options.FOVa_x = baseOptions.FOVxOrig;
options.FOVa_y = baseOptions.FOVyOrig;
options.axial_fov = baseOptions.axialFOVOrig;
options.Nx = uint32(baseOptions.NxOrig);
options.Ny = uint32(baseOptions.NyOrig);
options.Nz = uint32(baseOptions.NzOrig);

fullFovOptions = [];
needsHighRegion = (isfield(options, "vaimennus") && ~isempty(options.vaimennus)) ...
    || (isfield(options, "maskBP") && (iscell(options.maskBP) || numel(options.maskBP) > 1));
if needsHighRegion
    fullFovOptions = mr_compare_make_full_fov_options(baseOptions, cfg);
    if nargin < 3 || isempty(highRegion)
        highRegion = mr_compare_high_resolution_region(baseOptions, fullFovOptions);
    end
end

if isfield(options, "vaimennus") && ~isempty(options.vaimennus)
    options.vaimennus = crop_attenuation( ...
        options.vaimennus, baseOptions, fullFovOptions);
end

if isfield(options, "maskBP") && (iscell(options.maskBP) || numel(options.maskBP) > 1)
    fullSize = double([baseOptions.Nx(1), baseOptions.Ny(1), baseOptions.Nz(1)]);
    truncatedSize = double([options.Nx(1), options.Ny(1), options.Nz(1)]);
    options.maskBP = mr_compare_crop_backprojection_mask( ...
        options.maskBP, highRegion, fullSize, truncatedSize);
end

saveIterations = mr_compare_method_save_iterations(cfg);
options.Niter = uint32(max(saveIterations));
options.save_iter = false;
options.saveNIter = uint32(saveIterations(:)' - 1);
options.x0 = mr_compare_initial_value(options, baseOptions, "truncated");
end

function attenuation = crop_attenuation(attenuation, highParam, fullParam)
if iscell(attenuation)
    for frame = 1:numel(attenuation)
        attenuation{frame} = crop_attenuation_frame(attenuation{frame}, highParam, fullParam);
    end
else
    attenuation = crop_attenuation_frame(attenuation, highParam, fullParam);
end
end

function cropped = crop_attenuation_frame(attenuation, highParam, fullParam)
if isempty(attenuation) || isscalar(attenuation)
    cropped = attenuation;
    return
end

fullSize = double([fullParam.Nx(1), fullParam.Ny(1), fullParam.Nz(1)]);
truncatedSize = double([highParam.NxOrig, highParam.NyOrig, highParam.NzOrig]);
attenuationSize = double([size(attenuation, 1), size(attenuation, 2), size(attenuation, 3)]);

if isvector(attenuation)
    if numel(attenuation) == prod(fullSize)
        attenuation = reshape(attenuation, fullSize);
        attenuationSize = fullSize;
    elseif numel(attenuation) == prod(truncatedSize)
        cropped = reshape(attenuation, truncatedSize);
        return
    else
        error("mr_compare:AttenuationSize", ...
            "Cannot map %d attenuation values to full grid [%s] or ROI [%s].", ...
            numel(attenuation), num2str(fullSize), num2str(truncatedSize));
    end
end

if isequal(attenuationSize, truncatedSize)
    cropped = attenuation;
elseif isequal(attenuationSize, fullSize)
    if ndims(attenuation) <= 3
        cropped = mr_compare_crop_high_resolution_region(attenuation, highParam, fullParam);
    else
        frameCount = size(attenuation, 4);
        cropped = zeros([truncatedSize, frameCount], "like", attenuation);
        for frame = 1:frameCount
            cropped(:, :, :, frame) = mr_compare_crop_high_resolution_region( ...
                attenuation(:, :, :, frame), highParam, fullParam);
        end
    end
else
    error("mr_compare:AttenuationSize", ...
        "Attenuation size [%s] matches neither full grid [%s] nor ROI [%s].", ...
        num2str(attenuationSize), num2str(fullSize), num2str(truncatedSize));
end
end
