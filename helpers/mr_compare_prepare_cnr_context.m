function [context, metricConfig] = mr_compare_prepare_cnr_context(cfg, metrics, highParam, fullParam)
%MR_COMPARE_PREPARE_CNR_CONTEXT Load high-resolution ROI masks for signal metrics.

metrics = lower(string(metrics(:)'));
metricConfig = cfg;
context = struct( ...
    "enabled", false, ...
    "metrics", metrics, ...
    "source", "none", ...
    "maskVariable", "", ...
    "fullMask", [], ...
    "highResolutionMask", [], ...
    "signalMask", [], ...
    "hotSignalMask", [], ...
    "coldSignalMask", [], ...
    "backgroundMask", [], ...
    "phantomMask", [], ...
    "metricConfig", struct());

needsCnr = any(ismember(metrics, ["cnr" "cnr_hot" "cnr_cold"]));
needsWallCavity = any(metrics == "cnr_wall_cavity");
needsPhantom = any(ismember(metrics, ["ms_ssim" "ssim"]));
if isempty(metrics) || ~(needsCnr || needsWallCavity || needsPhantom)
    return
end

if ~isfield(cfg, "groundTruthFile") || strlength(string(cfg.groundTruthFile)) == 0
    error("CNR and phantom-masked SSIM require cfg.groundTruthFile because the mask is loaded from the same MAT file.");
end
if ~isfield(cfg, "cnrMaskVariable") || strlength(string(cfg.cnrMaskVariable)) == 0
    error("CNR and phantom-masked SSIM require cfg.cnrMaskVariable. Use labels 1=hot sphere, 2=phantom background, 3=cold sphere, 4=other phantom, 0=outside.");
end

[fullMask, highMask, highRegion] = load_cnr_mask(cfg, highParam, fullParam);
hotSignalMask = highMask == 1;
coldSignalMask = highMask == 3;
signalMask = hotSignalMask | coldSignalMask;
backgroundMask = highMask == 2;
phantomMask = highMask > 0;
if needsWallCavity && (~any(hotSignalMask(:)) || ~any(coldSignalMask(:)))
    error("mr_compare:XcatLvMaskRequired", ...
        "Wall-to-cavity CNR requires both LV wall and LV cavity voxels after cropping.");
end
if needsCnr && ~any(signalMask(:))
    error("ROI mask '%s' must contain hot or cold sphere voxels after cropping.", ...
        string(cfg.cnrMaskVariable));
end
if needsCnr && ~any(backgroundMask(:))
    error("CNR mask '%s' must contain label 2 background voxels after cropping.", ...
        string(cfg.cnrMaskVariable));
end

metricConfig.cnrSignalMask = signalMask;
metricConfig.cnrHotSignalMask = hotSignalMask;
metricConfig.cnrColdSignalMask = coldSignalMask;
metricConfig.cnrBackgroundMask = backgroundMask;
metricConfig.phantomMask = phantomMask;

context.enabled = true;
context.source = string(cfg.groundTruthFile);
context.maskVariable = string(cfg.cnrMaskVariable);
context.fullMask = fullMask;
context.highResolutionMask = highMask;
context.highResolutionRegion = highRegion;
context.signalMask = signalMask;
context.hotSignalMask = hotSignalMask;
context.coldSignalMask = coldSignalMask;
context.backgroundMask = backgroundMask;
context.phantomMask = phantomMask;
context.metricConfig = struct( ...
    "cnrSignalMask", signalMask, ...
    "cnrHotSignalMask", hotSignalMask, ...
    "cnrColdSignalMask", coldSignalMask, ...
    "cnrBackgroundMask", backgroundMask, ...
    "phantomMask", phantomMask);
end

function [fullMask, highMask, highRegion] = load_cnr_mask(cfg, highParam, fullParam)
fileName = string(cfg.groundTruthFile);
if ~isfile(fileName)
    error("cfg.groundTruthFile does not exist: %s", fileName);
end

data = load(fileName);
variableName = string(cfg.cnrMaskVariable);
if ~isfield(data, variableName)
    error("Variable '%s' was not found in %s.", variableName, fileName);
end

mask = squeeze(single(data.(variableName)));
sourceGrid = load_grid_metadata(data);
[fullMask, highMask, highRegion] = place_mask(mask, highParam, fullParam, sourceGrid);
end

function [fullMask, highMask, highRegion] = place_mask(mask, highParam, fullParam, sourceGrid)
fullSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
highSize = double([highParam.NxOrig, highParam.NyOrig, highParam.NzOrig]);
highRegion = mr_compare_high_resolution_region(highParam, fullParam);

if ~isempty(sourceGrid)
    fullMask = resample_to_full_grid(mask, sourceGrid, fullParam);
    highMask = mr_compare_crop_high_resolution_region(fullMask, highParam, fullParam, "nearest");
elseif isequal(size(mask), fullSize) || numel(mask) == prod(fullSize)
    fullMask = reshape(mask, fullSize);
    highMask = mr_compare_crop_high_resolution_region(fullMask, highParam, fullParam, "nearest");
elseif isequal(size(mask), highSize) || numel(mask) == prod(highSize)
    fullMask = [];
    highMask = reshape(mask, highSize);
else
    error("CNR mask size [%s] does not match full-FOV size [%s] or high-resolution ROI size [%s].", ...
        num2str(size(mask)), num2str(fullSize), num2str(highSize));
end

if ~isempty(fullMask)
    fullMask = uint8(round(fullMask));
end
highMask = uint8(round(highMask));
end

function sourceGrid = load_grid_metadata(data)
sourceGrid = [];
if isfield(data, "grid") && isstruct(data.grid)
    sourceGrid = data.grid;
elseif isfield(data, "metadata") && isstruct(data.metadata)
    metadata = data.metadata;
    if isfield(metadata, "mapGrid") && isstruct(metadata.mapGrid)
        sourceGrid = metadata.mapGrid;
    elseif isfield(metadata, "grid") && isstruct(metadata.grid)
        sourceGrid = metadata.grid;
    end
end
end

function fullMask = resample_to_full_grid(mask, sourceGrid, fullParam)
sourceGrid = normalize_grid(sourceGrid, size(mask));
targetGrid = grid_from_param(fullParam);

if numel(mask) == prod(sourceGrid.size) && ~isequal(size(mask), sourceGrid.size)
    mask = reshape(mask, sourceGrid.size);
end
if ~isequal(size(mask), sourceGrid.size)
    error("CNR mask size [%s] does not match metadata grid size [%s].", ...
        num2str(size(mask)), num2str(sourceGrid.size));
end

[sourceX, sourceY, sourceZ] = grid_axes(sourceGrid);
[targetX, targetY, targetZ] = grid_axes(targetGrid);
[targetXq, targetYq, targetZq] = ndgrid(targetX, targetY, targetZ);

interpolant = griddedInterpolant({sourceX, sourceY, sourceZ}, mask, "nearest", "none");
fullMask = single(interpolant(targetXq, targetYq, targetZq));
fullMask(~isfinite(fullMask)) = single(0);
end

function grid = normalize_grid(grid, volumeSize)
volumeSize = double(volumeSize(1:3));
if ~isfield(grid, "size") || isempty(grid.size)
    grid.size = volumeSize;
else
    grid.size = double(grid.size(1:3));
end
if ~isfield(grid, "spacingMm") || isempty(grid.spacingMm)
    if all(isfield(grid, ["FOVa_x" "FOVa_y" "axial_fov"]))
        fov = [scalar_first(grid.FOVa_x), scalar_first(grid.FOVa_y), scalar_first(grid.axial_fov)];
        grid.spacingMm = fov ./ grid.size;
    else
        error("CNR mask grid metadata must include spacingMm or FOVa_x/FOVa_y/axial_fov.");
    end
else
    grid.spacingMm = double(grid.spacingMm(1:3));
end
if ~isfield(grid, "centerOmegaMm") || isempty(grid.centerOmegaMm)
    error("CNR mask grid metadata must include centerOmegaMm.");
end
grid.centerOmegaMm = double(grid.centerOmegaMm(1:3));
if any(grid.size ~= volumeSize)
    error("CNR mask metadata grid size [%s] does not match mask size [%s].", ...
        num2str(grid.size), num2str(volumeSize));
end
end

function grid = grid_from_param(param)
grid = struct();
grid.size = double([param.Nx, param.Ny, param.Nz]);
grid.spacingMm = double([param.FOVa_x(1), param.FOVa_y(1), param.axial_fov(1)]) ./ grid.size;
grid.centerOmegaMm = double([param.oOffsetX, param.oOffsetY, param.oOffsetZ]);
end

function [x, y, z] = grid_axes(grid)
x = axis_centers(grid.centerOmegaMm(1), grid.spacingMm(1), grid.size(1));
y = axis_centers(grid.centerOmegaMm(2), grid.spacingMm(2), grid.size(2));
z = axis_centers(grid.centerOmegaMm(3), grid.spacingMm(3), grid.size(3));
end

function axis = axis_centers(center, spacing, n)
axis = center + ((0:n - 1) - (n - 1) / 2) * spacing;
end

function value = scalar_first(value)
value = double(value);
value = value(1);
end
