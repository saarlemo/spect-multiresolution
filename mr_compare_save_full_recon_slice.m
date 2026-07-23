function plotFile = mr_compare_save_full_recon_slice(sliceData, cfg, fileStem, titleLabel)
%MR_COMPARE_SAVE_FULL_RECON_SLICE Save a full-FOV context plot.

if nargin < 3 || strlength(string(fileStem)) == 0
    fileStem = "full_recon";
end
if nargin < 4 || strlength(string(titleLabel)) == 0
    titleLabel = "Full FOV";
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
if ~isfield(cfg, "sliceFigureSize")
    cfg.sliceFigureSize = [1000 1000];
end
cfg.sliceFigureSize = double(cfg.sliceFigureSize);
if isscalar(cfg.sliceFigureSize)
    cfg.sliceFigureSize = [cfg.sliceFigureSize cfg.sliceFigureSize];
end
plotFile = string(fullfile(cfg.outputDir, cfg.experimentName + "_" + string(fileStem) + ".pdf"));
fig = mr_compare_create_figure(cfg.sliceFigureSize);
ax = gca;
% Export the sampled reconstruction as one compact image object while
% retaining vector text, color scale, and ROI geometry.
imagesc(ax, sliceData.image, full_recon_clim(sliceData.image, cfg));
axis(ax, "image");
axis(ax, "off");
mr_compare_apply_colormap(cfg);
if user_slice_clim_is_set(cfg)
    mr_compare_apply_axes_text_options(cfg, ax);
else
    colorbarAxes = mr_compare_vector_colorbar(ax, full_recon_clim(sliceData.image, cfg));
    mr_compare_apply_axes_text_options(cfg, ax);
    mr_compare_apply_axes_text_options(cfg, colorbarAxes);
end
hold(ax, "on");
rectangle(ax, "Position", sliceData.highResolutionRectangle, ...
    "EdgeColor", "r", "LineWidth", 1.5);
if cfg.showPlotTitles
    title(ax, string(titleLabel) + " iteration " + string(sliceData.reconstructionIteration) ...
        + " slice " + string(sliceData.fullFovSliceIndex), ...
        "Interpreter", mr_compare_text_interpreter(cfg));
end
mr_compare_export_slice_figure(fig, plotFile);
close(fig);
end

function clim = full_recon_clim(img, cfg)
% Keep the context plot independent from cropped comparison color limits.
if ~user_slice_clim_is_set(cfg)
    cfg.sliceClim = [];
end
clim = mr_compare_slice_clim(img, cfg);
end

function tf = user_slice_clim_is_set(cfg)
tf = isfield(cfg, "sliceClim") && ~isempty(cfg.sliceClim);
end
