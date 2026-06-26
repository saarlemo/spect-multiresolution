function outputFile = mr_compare_save_attenuation_map(options, cfg, fullParam, highRegion)
%MR_COMPARE_SAVE_ATTENUATION_MAP Save the aligned attenuation map as a MAT template.

outputFile = "";
if ~isfield(cfg, "saveAttenuationMap") || ~logical(cfg.saveAttenuationMap)
    return
end

if ~isfield(options, "vaimennus") || isempty(options.vaimennus) || isscalar(options.vaimennus)
    warning("mr_compare:AttenuationMapUnavailable", ...
        "cfg.saveAttenuationMap is true, but options.vaimennus is empty or scalar.");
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

attenuationMap = normalize_attenuation_map(options.vaimennus, options, fullParam);
metadata = attenuation_metadata(options, fullParam, highRegion);
save(outputFile, "attenuationMap", "metadata", "-v7.3");
fprintf("Saved aligned attenuation map to %s\n", outputFile);
end

function attenuationMap = normalize_attenuation_map(attenuationMap, options, fullParam)
if iscell(attenuationMap)
    attenuationMap = attenuationMap{1};
end

attenuationMap = squeeze(single(attenuationMap));
fullSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
optionSize = double([options.Nx, options.Ny, options.Nz]);

if isequal(size(attenuationMap), fullSize) || numel(attenuationMap) == prod(fullSize)
    attenuationMap = reshape(attenuationMap, fullSize);
elseif isequal(size(attenuationMap), optionSize) || numel(attenuationMap) == prod(optionSize)
    attenuationMap = reshape(attenuationMap, optionSize);
else
    warning("mr_compare:AttenuationMapShape", ...
        "Saving attenuation map with original size [%s]; it did not match full-FOV size [%s].", ...
        num2str(size(attenuationMap)), num2str(fullSize));
end
end

function metadata = attenuation_metadata(options, fullParam, highRegion)
names = ["Nx" "Ny" "Nz" "NxOrig" "NyOrig" "NzOrig" ...
    "FOVa_x" "FOVa_y" "axial_fov" "FOVxOrig" "FOVyOrig" "axialFOVOrig" ...
    "oOffsetX" "oOffsetY" "oOffsetZ" "eFOVSize" "eFOVShift"];
metadata = struct();
for name = names
    if isfield(options, name)
        metadata.(name) = options.(name);
    end
end
metadata.fullFovSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
metadata.highResolutionRegion = highRegion;
end
