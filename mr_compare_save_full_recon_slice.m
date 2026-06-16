function plotFile = mr_compare_save_full_recon_slice(sliceData, cfg)
%MR_COMPARE_SAVE_FULL_RECON_SLICE Save full-FOV reconstruction context plot.

plotFile = string(fullfile(cfg.outputDir, cfg.experimentName + "_full_recon.pdf"));
fig = figure("Visible", "off", "Color", "w");
imagesc(sliceData.image, slice_clim(sliceData.image, cfg));
axis image off
colormap gray
colorbar
hold on
rectangle("Position", sliceData.highResolutionRectangle, ...
    "EdgeColor", "r", "LineWidth", 1.5);
title("Full FOV iteration " + string(sliceData.reconstructionIteration) ...
    + " slice " + string(sliceData.fullFovSliceIndex));
exportgraphics(fig, plotFile, "ContentType", "vector");
close(fig);
end

function clim = slice_clim(img, cfg)
if isfield(cfg, "sliceClim") && ~isempty(cfg.sliceClim)
    clim = double(cfg.sliceClim);
    return
end

values = double(img(:));
values = values(isfinite(values));
if isempty(values)
    clim = [0 1];
    return
end

clim = prctile(values, [1 99.5]);
if clim(1) == clim(2)
    clim = [min(values) max(values)];
end
if clim(1) == clim(2)
    clim = clim(1) + [-0.5 0.5];
end
end
