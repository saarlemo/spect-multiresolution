function outputFile = mr_compare_save_attenuation_map(options, cfg, fullParam, highRegion)
%MR_COMPARE_SAVE_ATTENUATION_MAP Save the aligned CT mu-map as a MAT template.

outputFile = "";
if ~isfield(cfg, "saveAttenuationMap") || ~logical(cfg.saveAttenuationMap)
    return
end

try
    [alignedCtMuMap, sourceField] = select_aligned_mu_map(options, fullParam);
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

metadata = attenuation_metadata(options, fullParam, highRegion, sourceField);
attenuationMap = alignedCtMuMap; % Backward-compatible alias.
save(outputFile, "alignedCtMuMap", "attenuationMap", "metadata", "-v7.3");
fprintf("Saved aligned CT mu-map to %s\n", outputFile);
end

function [muMap, sourceField] = select_aligned_mu_map(options, fullParam)
preferredFields = ["alignedCtMuMap" "veritonCTMuMap" "ctMuMap" "muMap"];
for field = preferredFields
    if isfield(options, field) && ~isempty(options.(field))
        muMap = normalize_mu_map(options.(field), options, fullParam, true);
        sourceField = field;
        return
    end
end

if isfield(options, "vaimennus") && ~isempty(options.vaimennus)
    [muMap, isImageVolume] = normalize_mu_map(options.vaimennus, options, fullParam, false);
    if isImageVolume
        sourceField = "vaimennus";
        return
    end
end

error("expected options.veritonCTMuMap or another aligned 3-D CT mu-map field.");
end

function [muMap, isImageVolume] = normalize_mu_map(muMap, options, fullParam, allowVectorReshape)
if iscell(muMap)
    muMap = muMap{1};
end

muMap = squeeze(single(muMap));
fullSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
optionSize = double([options.Nx, options.Ny, options.Nz]);
isImageVolume = false;

if isequal(size(muMap), fullSize)
    isImageVolume = true;
elseif isequal(size(muMap), optionSize)
    isImageVolume = true;
elseif allowVectorReshape && numel(muMap) == prod(fullSize)
    muMap = reshape(muMap, fullSize);
    isImageVolume = true;
elseif allowVectorReshape && numel(muMap) == prod(optionSize)
    muMap = reshape(muMap, optionSize);
    isImageVolume = true;
else
    if allowVectorReshape
        error("mu-map size [%s] does not match full-FOV size [%s] or options size [%s].", ...
            num2str(size(muMap)), num2str(fullSize), num2str(optionSize));
    end
    return
end

if any(~isfinite(muMap(:)))
    error("mu-map contains non-finite values.");
end
end

function metadata = attenuation_metadata(options, fullParam, highRegion, sourceField)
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
metadata.fullFovSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
metadata.highResolutionRegion = highRegion;
end
