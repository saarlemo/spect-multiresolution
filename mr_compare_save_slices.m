function sliceFiles = mr_compare_save_slices(gtHigh, caseVolumes, cfg)
%MR_COMPARE_SAVE_SLICES Save one comparison slice per reconstruction as PDF.

sliceFiles = strings(0, 1);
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

sliceFiles(end + 1, 1) = save_one(gtHigh, "ground_truth_highres", sliceDim, sliceIndex, clim, cfg, cfg.groundTruthIterations);
for ii = 1:numel(caseNames)
    name = caseNames{ii};
    vol = caseVolumes.(name);
    idx = min(sliceIndex, size(vol, sliceDim));
    sliceFiles(end + 1, 1) = save_one(vol, name, sliceDim, idx, clim, cfg, cfg.slicePlotIteration); %#ok<AGROW>
end
end

function plotFile = save_one(volume, name, sliceDim, sliceIndex, clim, cfg, reconstructionIteration)
fig = figure("Visible", "off", "Color", "w");
img = extract_slice(volume, sliceDim, sliceIndex);
imagesc(img, clim);
axis image off
colormap gray
colorbar
name = string(name);
iterationText = string(reconstructionIteration);
sliceText = string(sliceIndex);
title(plot_label(name) + " iteration " + iterationText + " slice " + sliceText);
fileName = cfg.experimentName + "_" + plot_slug(name) + "_iter" + iterationText + "_slice.pdf";
plotFile = string(fullfile(cfg.outputDir, fileName));
exportgraphics(fig, plotFile, "ContentType", "vector");
close(fig);
end

function label = plot_label(name)
if name == "naive"
    label = "Truncated FOV";
else
    label = strrep(name, "_", " ");
end
end

function slug = plot_slug(name)
if name == "naive"
    slug = "truncated";
else
    slug = name;
end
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
