function plotFile = mr_compare_plot_timing(timingTable, cfg)
%MR_COMPARE_PLOT_TIMING Save cumulative reconstruction-time plot as a PDF.

if ~isfield(cfg, "iterationTimingPlotFile")
    cfg.iterationTimingPlotFile = "";
end
plotFile = string(cfg.iterationTimingPlotFile);
if strlength(plotFile) == 0
    plotFile = fullfile(cfg.outputDir, cfg.experimentName + "_cumulative_time.pdf");
end

if isempty(timingTable) || height(timingTable) == 0
    warning("mr_compare:NoTimingPlot", ...
        "No per-iteration timing rows were available for cumulative-time plotting.");
    return
end

cfg = plot_defaults(cfg);
interpreter = mr_compare_text_interpreter(cfg);
fig = mr_compare_create_figure(cfg.metricTimingFigureSize);
hold on
groups = mr_compare_order_method_names(timingTable.method);
for gg = 1:numel(groups)
    rows = timingTable.method == groups(gg);
    methodTiming = sortrows(timingTable(rows, :), "iteration");
    plot(methodTiming.iteration, methodTiming.cumulativeSeconds, "-", ...
        "DisplayName", timing_label(groups(gg)));
end
xlabel("Iteration", "Interpreter", interpreter);
ylabel("Cumulative elapsed time (s)", "Interpreter", interpreter);
grid on
lgd = legend("Location", "best", "Interpreter", interpreter);
set(lgd, "Color", "w", "TextColor", "k", "EdgeColor", [0.8 0.8 0.8]);
mr_compare_apply_axes_text_options(cfg, gca);
if cfg.showPlotTitles
    title("Cumulative reconstruction time", "Interpreter", interpreter);
end
mr_compare_export_figure(fig, plotFile, cfg.metricTimingFigureSize);
close(fig);
end

function cfg = plot_defaults(cfg)
if ~isfield(cfg, "showPlotTitles")
    cfg.showPlotTitles = false;
end
cfg.showPlotTitles = logical(cfg.showPlotTitles);
if ~isfield(cfg, "useLatexInterpreter")
    cfg.useLatexInterpreter = true;
end
cfg.useLatexInterpreter = logical(cfg.useLatexInterpreter);
if ~isfield(cfg, "metricTimingFigureSize")
    cfg.metricTimingFigureSize = [600 400];
end
cfg.metricTimingFigureSize = double(cfg.metricTimingFigureSize);
if isscalar(cfg.metricTimingFigureSize)
    cfg.metricTimingFigureSize = [cfg.metricTimingFigureSize cfg.metricTimingFigureSize];
end
end

function label = timing_label(methodName)
methodName = string(methodName);
if methodName == "full_fov"
    label = "Full FOV";
elseif methodName == "truncated"
    label = "Truncated FOV";
elseif startsWith(methodName, "multires_")
    factorText = replace(extractAfter(methodName, "multires_"), "p", ".");
    label = "MR " + replace(factorText, "em", "e-");
else
    label = methodName;
end
end
