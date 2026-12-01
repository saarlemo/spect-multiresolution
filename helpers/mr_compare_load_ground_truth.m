function reference = mr_compare_load_ground_truth(cfg, highParam, fullParam)
%MR_COMPARE_LOAD_GROUND_TRUTH Load a true reference volume for comparison.

reference = struct( ...
    "enabled", false, ...
    "sourceFile", "", ...
    "variableName", "", ...
    "sourceGrid", [], ...
    "fullVolume", [], ...
    "highResolutionVolume", [], ...
    "highResolutionRegion", []);

if ~isfield(cfg, "groundTruthFile") || strlength(string(cfg.groundTruthFile)) == 0
    return
end

fileName = string(cfg.groundTruthFile);
if ~isfile(fileName)
    error("cfg.groundTruthFile does not exist: %s", fileName);
end

[volume, variableName, sourceGrid, totalActivityMBq] = load_volume(fileName, cfg);
[fullVolume, highVolume, highRegion] = place_volume(volume, highParam, fullParam, cfg, sourceGrid);
if ~isempty(totalActivityMBq)
    validateattributes(totalActivityMBq, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
    targetGrid = grid_from_param(fullParam);
    regriddedActivityMBq = sum(double(fullVolume(:))) * prod(targetGrid.spacingMm) / 1e6;
    if ~isfinite(regriddedActivityMBq) || regriddedActivityMBq <= 0
        error("mr_compare:InvalidGroundTruthActivity", ...
            "The activity-normalized ground truth must have positive activity on the full grid.");
    end
    scale = single(totalActivityMBq / regriddedActivityMBq);
    fullVolume = fullVolume .* scale;
    highVolume = highVolume .* scale;
end

reference.enabled = true;
reference.sourceFile = fileName;
reference.variableName = variableName;
reference.sourceGrid = sourceGrid;
reference.fullVolume = fullVolume;
reference.highResolutionVolume = highVolume;
reference.highResolutionRegion = highRegion;
end

function [volume, variableName, sourceGrid, totalActivityMBq] = load_volume(fileName, cfg)
data = load(fileName);
sourceGrid = load_grid_metadata(data);
totalActivityMBq = [];
if isfield(data, "groundTruthTotalActivityMBq")
    totalActivityMBq = data.groundTruthTotalActivityMBq;
end
if isfield(cfg, "groundTruthVariable") && strlength(string(cfg.groundTruthVariable)) > 0
    variableName = string(cfg.groundTruthVariable);
    if ~isfield(data, variableName)
        error("Variable '%s' was not found in %s.", variableName, fileName);
    end
    volume = data.(variableName);
    return
end

names = string(fieldnames(data));
for ii = 1:numel(names)
    candidate = data.(names(ii));
    if isnumeric(candidate) || islogical(candidate)
        if numel(candidate) > 1
            variableName = names(ii);
            volume = candidate;
            return
        end
    end
end

error("No numeric ground-truth volume was found in %s. Set cfg.groundTruthVariable explicitly.", fileName);
end

function [fullVolume, highVolume, highRegion] = place_volume(volume, highParam, fullParam, cfg, sourceGrid)
volume = squeeze(single(volume));
fullSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
highSize = double([highParam.NxOrig, highParam.NyOrig, highParam.NzOrig]);
highRegion = mr_compare_high_resolution_region(highParam, fullParam);

if ~isempty(sourceGrid)
    fullVolume = resample_to_full_grid(volume, sourceGrid, fullParam, cfg);
    [highVolume, highRegion] = mr_compare_crop_high_resolution_region(fullVolume, highParam, fullParam);
elseif isequal(size(volume), fullSize) || numel(volume) == prod(fullSize)
    fullVolume = reshape(volume, fullSize);
    [highVolume, highRegion] = mr_compare_crop_high_resolution_region(fullVolume, highParam, fullParam);
elseif isequal(size(volume), highSize) || numel(volume) == prod(highSize)
    fullVolume = [];
    highVolume = reshape(volume, highSize);
else
    error("Ground-truth volume size [%s] does not match full-FOV size [%s] or high-resolution ROI size [%s].", ...
        num2str(size(volume)), num2str(fullSize), num2str(highSize));
end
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

function fullVolume = resample_to_full_grid(volume, sourceGrid, fullParam, cfg)
sourceGrid = normalize_grid(sourceGrid, size(volume));
targetGrid = grid_from_param(fullParam);

if numel(volume) == prod(sourceGrid.size) && ~isequal(size(volume), sourceGrid.size)
    volume = reshape(volume, sourceGrid.size);
end
if ~isequal(size(volume), sourceGrid.size)
    error("Ground-truth volume size [%s] does not match metadata grid size [%s].", ...
        num2str(size(volume)), num2str(sourceGrid.size));
end

[sourceX, sourceY, sourceZ] = grid_axes(sourceGrid);
[targetX, targetY, targetZ] = grid_axes(targetGrid);
[targetXq, targetYq, targetZq] = ndgrid(targetX, targetY, targetZ);

method = char(cfg.groundTruthInterpolation);
interpolant = griddedInterpolant({sourceX, sourceY, sourceZ}, volume, method, "none");
fullVolume = single(interpolant(targetXq, targetYq, targetZq));
fullVolume(~isfinite(fullVolume)) = single(cfg.groundTruthFillValue);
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
        error("Ground-truth grid metadata must include spacingMm or FOVa_x/FOVa_y/axial_fov.");
    end
else
    grid.spacingMm = double(grid.spacingMm(1:3));
end
if ~isfield(grid, "centerOmegaMm") || isempty(grid.centerOmegaMm)
    error("Ground-truth grid metadata must include centerOmegaMm.");
end
grid.centerOmegaMm = double(grid.centerOmegaMm(1:3));
if any(grid.size ~= volumeSize)
    error("Ground-truth metadata grid size [%s] does not match volume size [%s].", ...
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
