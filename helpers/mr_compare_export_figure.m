function mr_compare_export_figure(fig, plotFile, figureSize)
%MR_COMPARE_EXPORT_FIGURE Export a fixed-size light PDF.

if nargin < 3 || isempty(figureSize)
    figureSize = [600 400];
end
figureSize = double(figureSize);
if isscalar(figureSize)
    figureSize = [figureSize figureSize];
end

set(fig, ...
    "Color", "w", ...
    "Renderer", "painters", ...
    "InvertHardcopy", "off", ...
    "PaperUnits", "points", ...
    "PaperSize", figureSize, ...
    "PaperPosition", [0 0 figureSize(1) figureSize(2)]);
print(fig, plotFile, "-dpdf", "-vector");
end
