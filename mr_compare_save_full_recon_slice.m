function plotFile = mr_compare_save_full_recon_slice(sliceData, cfg, fileStem, titleLabel)
%MR_COMPARE_SAVE_FULL_RECON_SLICE Save full-FOV reconstruction context plot.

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
plotFile = string(fullfile(cfg.outputDir, cfg.experimentName + "_" + string(fileStem) + ".pdf"));
fig = figure("Visible", "off", "Color", "w");
imagesc(sliceData.image, full_recon_clim(sliceData.image, cfg));
axis image off
mr_compare_apply_colormap(cfg);
cb = colorbar;
mr_compare_apply_axes_text_options(cfg, gca, cb);
hold on
rectangle("Position", sliceData.highResolutionRectangle, ...
    "EdgeColor", "r", "LineWidth", 1.5);
if cfg.showPlotTitles
    title(string(titleLabel) + " iteration " + string(sliceData.reconstructionIteration) ...
        + " slice " + string(sliceData.fullFovSliceIndex), ...
        "Interpreter", mr_compare_text_interpreter(cfg));
end
exportgraphics(fig, plotFile, "ContentType", "vector");
close(fig);
end

function clim = full_recon_clim(img, cfg)
% Keep the context plot independent from cropped comparison color limits.
cfg.sliceClim = [];
clim = mr_compare_slice_clim(img, cfg);
end
