function fig = mr_compare_create_figure(figureSize)
%MR_COMPARE_CREATE_FIGURE Create a fixed-size light figure for exports.

if nargin < 1 || isempty(figureSize)
    figureSize = [600 400];
end
figureSize = double(figureSize);
if isscalar(figureSize)
    figureSize = [figureSize figureSize];
end

fig = figure( ...
    "Visible", "off", ...
    "Color", "w", ...
    "Units", "pixels", ...
    "Position", [100 100 figureSize(1) figureSize(2)], ...
    "Renderer", "painters", ...
    "InvertHardcopy", "off");
fig.PaperPositionMode = "auto";
end
