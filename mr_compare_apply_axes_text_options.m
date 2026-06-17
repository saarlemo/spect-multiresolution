function mr_compare_apply_axes_text_options(cfg, ax, colorbarHandle)
%MR_COMPARE_APPLY_AXES_TEXT_OPTIONS Apply interpreter to ticks/colorbar text.

if nargin < 2 || isempty(ax)
    ax = gca;
end
interpreter = char(mr_compare_text_interpreter(cfg));
set(ax, "TickLabelInterpreter", interpreter);
if nargin >= 3 && ~isempty(colorbarHandle) && isvalid(colorbarHandle)
    colorbarHandle.TickLabelInterpreter = interpreter;
end
end
