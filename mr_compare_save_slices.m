function sliceFiles = mr_compare_save_slices(gtHigh, caseVolumes, cfg)
%MR_COMPARE_SAVE_SLICES Save one comparison slice per reconstruction as PDF.

cfg = plot_defaults(cfg);
sliceFiles = strings(0, 1);
sliceDim = cfg.sliceDimension;
sliceIndex = cfg.sliceIndex;
if isempty(sliceIndex)
    sliceIndex = round(size(gtHigh, sliceDim) / 2);
end

caseNames = fieldnames(caseVolumes);
sharedClim = [];
if cfg.shareSliceColorScale
    sharedClim = shared_slice_clim(gtHigh, caseVolumes, cfg, sliceDim, sliceIndex);
end

sliceFiles(end + 1, 1) = save_one(gtHigh, "ground_truth_highres", sliceDim, sliceIndex, sharedClim, cfg, cfg.groundTruthIterations);
for ii = 1:numel(caseNames)
    name = caseNames{ii};
    vol = caseVolumes.(name);
    idx = min(sliceIndex, size(vol, sliceDim));
    sliceFiles(end + 1, 1) = save_one(vol, name, sliceDim, idx, sharedClim, cfg, cfg.slicePlotIteration); %#ok<AGROW>
end
end

function cfg = plot_defaults(cfg)
if ~isfield(cfg, "sliceClim")
    cfg.sliceClim = [];
end
if ~isfield(cfg, "shareSliceColorScale")
    cfg.shareSliceColorScale = true;
end
cfg.shareSliceColorScale = logical(cfg.shareSliceColorScale);
if ~isfield(cfg, "colormap")
    cfg.colormap = "gray";
end
if ~isfield(cfg, "showPlotTitles")
    cfg.showPlotTitles = false;
end
cfg.showPlotTitles = logical(cfg.showPlotTitles);
if ~isfield(cfg, "useLatexInterpreter")
    cfg.useLatexInterpreter = true;
end
cfg.useLatexInterpreter = logical(cfg.useLatexInterpreter);
end

function plotFile = save_one(volume, name, sliceDim, sliceIndex, clim, cfg, reconstructionIteration)
fig = figure("Visible", "off", "Color", "w");
img = extract_slice(volume, sliceDim, sliceIndex);
if isempty(clim)
    clim = mr_compare_slice_clim(img, cfg);
end
if isempty(clim)
    imagesc(img);
else
    imagesc(img, clim);
end
axis image off
mr_compare_apply_colormap(cfg);
cb = colorbar;
mr_compare_apply_axes_text_options(cfg, gca, cb);
name = string(name);
iterationText = string(reconstructionIteration);
sliceText = string(sliceIndex);
if cfg.showPlotTitles
    title(plot_label(name) + " iteration " + iterationText + " slice " + sliceText, ...
        "Interpreter", mr_compare_text_interpreter(cfg));
end
fileName = cfg.experimentName + "_" + plot_slug(name) + "_iter" + iterationText + "_slice.pdf";
plotFile = string(fullfile(cfg.outputDir, fileName));
exportgraphics(fig, plotFile, "ContentType", "vector");
close(fig);
end

function clim = shared_slice_clim(gtHigh, caseVolumes, cfg, sliceDim, sliceIndex)
clim = mr_compare_slice_clim([], cfg);
if ~isempty(clim)
    return
end

gtIndex = min(sliceIndex, size(gtHigh, sliceDim));
allValues = double(extract_slice(gtHigh, sliceDim, gtIndex));
allValues = allValues(:);
caseNames = fieldnames(caseVolumes);
for ii = 1:numel(caseNames)
    volume = caseVolumes.(caseNames{ii});
    index = min(sliceIndex, size(volume, sliceDim));
    image = extract_slice(volume, sliceDim, index);
    allValues = [allValues; double(image(:))]; %#ok<AGROW>
end
allValues = allValues(isfinite(allValues));
if isempty(allValues)
    clim = [0 1];
else
    clim = [min(allValues) max(allValues)];
    if clim(1) == clim(2)
        clim = clim(1) + [-0.5 0.5];
    end
end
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
