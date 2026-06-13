function mr_compare_save_slices(gtHigh, caseVolumes, cfg)
%MR_COMPARE_SAVE_SLICES Save one comparison slice per reconstruction as PDF.

sliceDim = cfg.sliceDimension;
sliceIndex = cfg.sliceIndex;
if isempty(sliceIndex)
    sliceIndex = round(size(gtHigh, sliceDim) / 2);
end

allValues = double(gtHigh(:));
caseNames = fieldnames(caseVolumes);
for ii = 1:numel(caseNames)
    allValues = [allValues; double(caseVolumes.(caseNames{ii})(:))]; %#ok<AGROW>
end
if isfield(cfg, "sliceClim") && ~isempty(cfg.sliceClim)
    clim = double(cfg.sliceClim);
else
    clim = prctile(allValues(isfinite(allValues)), [1 99.5]);
    if clim(1) == clim(2)
        clim = [min(allValues) max(allValues)];
    end
end

save_one(gtHigh, "ground_truth_highres", sliceDim, sliceIndex, clim, cfg, cfg.groundTruthIterations);
for ii = 1:numel(caseNames)
    name = caseNames{ii};
    vol = caseVolumes.(name);
    idx = min(sliceIndex, size(vol, sliceDim));
    save_one(vol, name, sliceDim, idx, clim, cfg, cfg.slicePlotIteration);
end
end

function save_one(volume, name, sliceDim, sliceIndex, clim, cfg, reconstructionIteration)
fig = figure("Visible", "off", "Color", "w");
img = extract_slice(volume, sliceDim, sliceIndex);
imagesc(img, clim);
axis image off
colormap gray
colorbar
name = string(name);
iterationText = string(reconstructionIteration);
sliceText = string(sliceIndex);
title(strrep(name, "_", " ") + " iteration " + iterationText + " slice " + sliceText);
fileName = cfg.experimentName + "_" + name + "_iter" + iterationText + "_slice.pdf";
exportgraphics(fig, fullfile(cfg.outputDir, fileName), "ContentType", "vector");
close(fig);
end

function img = extract_slice(volume, sliceDim, sliceIndex)
switch sliceDim
    case 1
        img = squeeze(volume(sliceIndex, :, :))';
    case 2
        img = squeeze(volume(:, sliceIndex, :))';
    otherwise
        img = squeeze(volume(:, :, sliceIndex));
end
end
