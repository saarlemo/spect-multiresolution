function reference = mr_compare_load_ground_truth(cfg, highParam, fullParam)
%MR_COMPARE_LOAD_GROUND_TRUTH Load a true reference volume for comparison.

reference = struct( ...
    "enabled", false, ...
    "sourceFile", "", ...
    "variableName", "", ...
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

[volume, variableName] = load_volume(fileName, cfg);
[fullVolume, highVolume, highRegion] = place_volume(volume, highParam, fullParam);

reference.enabled = true;
reference.sourceFile = fileName;
reference.variableName = variableName;
reference.fullVolume = fullVolume;
reference.highResolutionVolume = highVolume;
reference.highResolutionRegion = highRegion;
end

function [volume, variableName] = load_volume(fileName, cfg)
data = load(fileName);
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

function [fullVolume, highVolume, highRegion] = place_volume(volume, highParam, fullParam)
volume = squeeze(single(volume));
fullSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
highSize = double([highParam.NxOrig, highParam.NyOrig, highParam.NzOrig]);
highRegion = mr_compare_high_resolution_region(highParam, fullParam);

if isequal(size(volume), fullSize) || numel(volume) == prod(fullSize)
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
