function plotFile = mr_compare_plot_timing(timingTable, cfg)
%MR_COMPARE_PLOT_TIMING Save cumulative reconstruction-time plot as a PDF.

plotFile = string(cfg.iterationTimingPlotFile);
if strlength(plotFile) == 0
    plotFile = fullfile(cfg.outputDir, cfg.experimentName + "_cumulative_time.pdf");
end

if isempty(timingTable) || height(timingTable) == 0
    warning("mr_compare:NoTimingPlot", ...
        "No per-iteration timing rows were available for cumulative-time plotting.");
    return
end

fig = figure("Visible", "off", "Color", "w");
hold on
groups = unique(timingTable.method, "stable");
for gg = 1:numel(groups)
    rows = timingTable.method == groups(gg);
    methodTiming = sortrows(timingTable(rows, :), "iteration");
    plot(methodTiming.iteration, methodTiming.cumulativeSeconds, "-o", ...
        "DisplayName", timing_label(groups(gg)));
end
xlabel("OSEM iteration");
ylabel("Cumulative elapsed time (s)");
grid on
legend("Location", "best");
title("Cumulative reconstruction time");
exportgraphics(fig, plotFile, "ContentType", "vector");
close(fig);
end

function label = timing_label(methodName)
methodName = string(methodName);
if methodName == "full_fov"
    label = "Full FOV";
elseif methodName == "naive"
    label = "Naive truncated";
elseif startsWith(methodName, "multires_")
    label = "MR " + extractAfter(methodName, "multires_");
else
    label = methodName;
end
end
