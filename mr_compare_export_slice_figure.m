function mr_compare_export_slice_figure(fig, plotFile)
%MR_COMPARE_EXPORT_SLICE_FIGURE Export image slices without fixed-page padding.

set(fig, "Color", "w", "InvertHardcopy", "off");
exportgraphics(fig, plotFile, "ContentType", "vector", "BackgroundColor", "white");
end
