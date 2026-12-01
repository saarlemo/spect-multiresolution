function mr_compare_apply_axes_text_options(cfg, ax, colorbarHandle)
%MR_COMPARE_APPLY_AXES_TEXT_OPTIONS Apply interpreter to ticks/colorbar text.

if nargin < 2 || isempty(ax)
    ax = gca;
end
interpreter = char(mr_compare_text_interpreter(cfg));
set(ax, ...
    "TickLabelInterpreter", interpreter, ...
    "Color", "w", ...
    "XColor", "k", ...
    "YColor", "k", ...
    "ZColor", "k", ...
    "GridColor", [0.15 0.15 0.15], ...
    "MinorGridColor", [0.3 0.3 0.3]);
fig = ancestor(ax, "figure");
if ~isempty(fig) && isvalid(fig)
    set(fig, "Color", "w", "InvertHardcopy", "off");
end
if nargin >= 3 && ~isempty(colorbarHandle) && isvalid(colorbarHandle)
    colorbarHandle.TickLabelInterpreter = interpreter;
    colorbarHandle.Color = "k";
end
ax.XLabel.Color = "k";
ax.YLabel.Color = "k";
ax.ZLabel.Color = "k";
ax.Title.Color = "k";
end
