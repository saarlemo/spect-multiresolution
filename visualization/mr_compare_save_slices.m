function sliceFiles = mr_compare_save_slices(gtHigh, caseVolumes, cfg)
%MR_COMPARE_SAVE_SLICES Save one comparison slice per reconstruction as PDF.

cfg = plot_defaults(cfg);
sliceFiles = strings(0, 1);
sliceDim = cfg.sliceDimension;
sliceIndex = cfg.sliceIndex;
if isempty(sliceIndex)
    sliceIndex = round(reference_size(gtHigh, caseVolumes, sliceDim) / 2);
end

caseNames = cellstr(mr_compare_order_method_names(fieldnames(caseVolumes)));
sharedClim = [];
if cfg.shareSliceColorScale
    sharedClim = shared_slice_clim(gtHigh, caseVolumes, cfg);
end

if ~isempty(gtHigh)
    sliceFiles(end + 1, 1) = save_one(gtHigh, "ground_truth_highres", sliceDim, sliceIndex, sharedClim, cfg, "reference");
end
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
if ~isfield(cfg, "sliceFigureSize")
    cfg.sliceFigureSize = [1000 1000];
end
cfg.sliceFigureSize = double(cfg.sliceFigureSize);
if isscalar(cfg.sliceFigureSize)
    cfg.sliceFigureSize = [cfg.sliceFigureSize cfg.sliceFigureSize];
end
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
fig = mr_compare_create_figure(cfg.sliceFigureSize);
img = extract_slice(volume, sliceDim, sliceIndex);
if isempty(clim)
    clim = mr_compare_slice_clim(img, cfg);
end
ax = gca;
% The voxel grid is inherently sampled image data. Keep it as one compact
% image object so PDF viewers do not process one path per voxel;
% annotations and the color scale remain vector graphics.
imagesc(ax, img, clim);
axis(ax, "image");
axis(ax, "off");
mr_compare_apply_colormap(cfg);
if user_slice_clim_is_set(cfg)
    mr_compare_apply_axes_text_options(cfg, ax);
else
    colorbarAxes = mr_compare_vector_colorbar(ax, clim);
    mr_compare_apply_axes_text_options(cfg, ax);
    mr_compare_apply_axes_text_options(cfg, colorbarAxes);
end
name = string(name);
iterationText = string(reconstructionIteration);
sliceText = string(sliceIndex);
if cfg.showPlotTitles
    title(ax, plot_label(name) + " iteration " + iterationText + " slice " + sliceText, ...
        "Interpreter", mr_compare_text_interpreter(cfg));
end
fileName = cfg.experimentName + "_" + plot_slug(name) + "_iter" + iterationText + "_slice.pdf";
plotFile = string(fullfile(cfg.outputDir, fileName));
mr_compare_export_slice_figure(fig, plotFile);
close(fig);
end

function clim = shared_slice_clim(gtHigh, caseVolumes, cfg)
allValues = [];
if ~isempty(gtHigh)
    allValues = double(gtHigh(:));
end
caseNames = fieldnames(caseVolumes);
for ii = 1:numel(caseNames)
    allValues = [allValues; double(caseVolumes.(caseNames{ii})(:))]; %#ok<AGROW>
end
clim = mr_compare_slice_clim(allValues, cfg);
end

function value = reference_size(gtHigh, caseVolumes, sliceDim)
if ~isempty(gtHigh)
    value = size(gtHigh, sliceDim);
    return
end
caseNames = fieldnames(caseVolumes);
if isempty(caseNames)
    error("No volumes are available for slice plotting.");
end
value = size(caseVolumes.(caseNames{1}), sliceDim);
end

function label = plot_label(name)
if name == "truncated"
    label = "Truncated image volume";
elseif name == "full_fov"
    label = "Full image volume";
elseif startsWith(name, "multires_")
    factorText = replace(extractAfter(name, "multires_"), "p", ".");
    label = "MR " + replace(factorText, "em", "e-") + "x";
else
    label = strrep(name, "_", " ");
end
end

function slug = plot_slug(name)
if name == "truncated"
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

function tf = user_slice_clim_is_set(cfg)
tf = isfield(cfg, "sliceClim") && ~isempty(cfg.sliceClim);
end
