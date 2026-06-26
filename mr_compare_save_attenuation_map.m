function outputFile = mr_compare_save_attenuation_map(options, cfg, fullParam, highRegion)
%MR_COMPARE_SAVE_ATTENUATION_MAP Save the aligned CT mu-map as a MAT template.

outputFile = "";
if ~isfield(cfg, "saveAttenuationMap") || ~logical(cfg.saveAttenuationMap)
    return
end

try
    [alignedCtMuMap, sourceField, grid] = select_aligned_mu_map(options, fullParam);
catch ME
    warning("mr_compare:AttenuationMapUnavailable", ...
        "cfg.saveAttenuationMap is true, but an aligned CT mu-map was unavailable: %s", ...
        ME.message);
    return
end

outputFile = string(cfg.attenuationMapFile);
if strlength(outputFile) == 0
    outputFile = fullfile(cfg.outputDir, cfg.experimentName + "_attenuation_map.mat");
end
outputDir = fileparts(outputFile);
if strlength(string(outputDir)) > 0 && ~exist(outputDir, "dir")
    mkdir(outputDir);
end

metadata = attenuation_metadata(options, fullParam, highRegion, sourceField, grid);
attenuationMap = alignedCtMuMap; % Backward-compatible alias.
save(outputFile, "alignedCtMuMap", "attenuationMap", "grid", "metadata", "-v7.3");
fprintf("Saved aligned CT mu-map to %s (%s, size %s)\n", ...
    outputFile, sourceField, num2str(size(alignedCtMuMap)));
end

function [muMap, sourceField, grid] = select_aligned_mu_map(options, fullParam)
if isfield(options, "veritonProjectionCTMuMap") && ~isempty(options.veritonProjectionCTMuMap) ...
        && isfield(options, "veritonProjectionCTGrid") && ~isempty(options.veritonProjectionCTGrid)
    muMap = validate_mu_map(options.veritonProjectionCTMuMap);
    grid = grid_from_struct(options.veritonProjectionCTGrid, size(muMap));
    sourceField = "veritonProjectionCTMuMap";
    return
end

preferredFields = ["alignedCtMuMap" "veritonCTMuMap" "ctMuMap" "muMap"];
for field = preferredFields
    if isfield(options, field) && ~isempty(options.(field))
        [muMap, ~, grid] = normalize_mu_map(options.(field), options, fullParam, true);
        sourceField = field;
        return
    end
end

if isfield(options, "vaimennus") && ~isempty(options.vaimennus)
    [muMap, isImageVolume, grid] = normalize_mu_map(options.vaimennus, options, fullParam, false);
    if isImageVolume
        sourceField = "vaimennus";
        return
    end
end

error("expected options.veritonCTMuMap or another aligned 3-D CT mu-map field.");
end

function [muMap, isImageVolume, grid] = normalize_mu_map(muMap, options, fullParam, allowVectorReshape)
if iscell(muMap)
    muMap = muMap{1};
end

muMap = validate_mu_map(muMap);
fullSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
optionSize = double([options.Nx, options.Ny, options.Nz]);
isImageVolume = false;
grid = struct();

if isequal(size(muMap), fullSize)
    isImageVolume = true;
    grid = grid_from_param(fullParam, fullSize);
elseif isequal(size(muMap), optionSize)
    isImageVolume = true;
    grid = grid_from_param(options, optionSize);
elseif allowVectorReshape && numel(muMap) == prod(fullSize)
    muMap = reshape(muMap, fullSize);
    isImageVolume = true;
    grid = grid_from_param(fullParam, fullSize);
elseif allowVectorReshape && numel(muMap) == prod(optionSize)
    muMap = reshape(muMap, optionSize);
    isImageVolume = true;
    grid = grid_from_param(options, optionSize);
else
    if allowVectorReshape
        error("mu-map size [%s] does not match full-FOV size [%s] or options size [%s].", ...
            num2str(size(muMap)), num2str(fullSize), num2str(optionSize));
    end
    return
end
end

function muMap = validate_mu_map(muMap)
if iscell(muMap)
    muMap = muMap{1};
end
muMap = squeeze(single(muMap));
if any(~isfinite(muMap(:)))
    error("mu-map contains non-finite values.");
end
end

function metadata = attenuation_metadata(options, fullParam, highRegion, sourceField, grid)
names = ["Nx" "Ny" "Nz" "NxOrig" "NyOrig" "NzOrig" ...
    "FOVa_x" "FOVa_y" "axial_fov" "FOVxOrig" "FOVyOrig" "axialFOVOrig" ...
    "oOffsetX" "oOffsetY" "oOffsetZ" "eFOVSize" "eFOVShift" ...
    "veritonAttenuationDomain" "CT_attenuation" "keV"];
metadata = struct();
for name = names
    if isfield(options, name)
        metadata.(name) = options.(name);
    end
end
metadata.mapVariable = "alignedCtMuMap";
metadata.sourceField = sourceField;
metadata.muUnits = "1/mm";
metadata.mapGrid = grid;
metadata.templateUse = ...
    "Edit alignedCtMuMap or a copy of it into activity values, then set cfg.groundTruthFile to this MAT file.";
metadata.fullFovSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
metadata.highResolutionRegion = highRegion;
end

function grid = grid_from_struct(grid, mapSize)
if nargin < 2 || isempty(mapSize)
    mapSize = [];
end
if isempty(grid) || ~isstruct(grid)
    error("scanner-grid mu-map is missing veritonProjectionCTGrid metadata.");
end
grid = normalize_grid(grid, mapSize);
end

function grid = grid_from_param(param, mapSize)
grid = struct();
grid.size = double(mapSize(1:3));
grid.FOVa_x = scalar_first(param.FOVa_x);
grid.FOVa_y = scalar_first(param.FOVa_y);
grid.axial_fov = scalar_first(param.axial_fov);
grid.spacingMm = double([grid.FOVa_x grid.FOVa_y grid.axial_fov]) ./ grid.size;
grid.centerOmegaMm = double([param.oOffsetX param.oOffsetY param.oOffsetZ]);
if isfield(param, "useEFOV") && logical(param.useEFOV) ...
        && isfield(param, "eFOVShift") && ~isempty(param.eFOVShift)
    grid.centerOmegaMm = grid.centerOmegaMm + double(param.eFOVShift(:).');
end
grid.coordinateSystem = "OMEGA scanner coordinates";
end

function grid = normalize_grid(grid, mapSize)
if ~isfield(grid, "size") || isempty(grid.size)
    if isempty(mapSize)
        error("grid metadata must include size.");
    end
    grid.size = double(mapSize(1:3));
else
    grid.size = double(grid.size(1:3));
end
if ~isempty(mapSize) && any(grid.size ~= double(mapSize(1:3)))
    error("grid size [%s] does not match mu-map size [%s].", ...
        num2str(grid.size), num2str(mapSize(1:3)));
end
if ~isfield(grid, "spacingMm") || isempty(grid.spacingMm)
    fov = [scalar_first(grid.FOVa_x), scalar_first(grid.FOVa_y), scalar_first(grid.axial_fov)];
    grid.spacingMm = double(fov) ./ grid.size;
else
    grid.spacingMm = double(grid.spacingMm(1:3));
end
if ~isfield(grid, "centerOmegaMm") || isempty(grid.centerOmegaMm)
    error("grid metadata must include centerOmegaMm.");
end
grid.centerOmegaMm = double(grid.centerOmegaMm(1:3));
if ~isfield(grid, "FOVa_x") || isempty(grid.FOVa_x)
    grid.FOVa_x = grid.spacingMm(1) * grid.size(1);
end
if ~isfield(grid, "FOVa_y") || isempty(grid.FOVa_y)
    grid.FOVa_y = grid.spacingMm(2) * grid.size(2);
end
if ~isfield(grid, "axial_fov") || isempty(grid.axial_fov)
    grid.axial_fov = grid.spacingMm(3) * grid.size(3);
end
grid.coordinateSystem = "OMEGA scanner coordinates";
end

function value = scalar_first(value)
value = double(value);
value = value(1);
end
