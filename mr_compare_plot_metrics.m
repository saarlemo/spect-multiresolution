function mr_compare_plot_metrics(metricsTable, cfg)
%MR_COMPARE_PLOT_METRICS Save metric-vs-iteration plots as PDFs.

metricNames = setdiff(metricsTable.Properties.VariableNames, ["model" "iteration" "voxelFactor"], "stable");
for ii = 1:numel(metricNames)
    metricName = metricNames{ii};
    fig = figure("Visible", "off", "Color", "w");
    hold on
    groups = unique(metricsTable.model, "stable");
    for gg = 1:numel(groups)
        modelRows = metricsTable.model == groups(gg);
        if groups(gg) == "multiresolution"
            factors = unique(metricsTable.voxelFactor(modelRows & ~isnan(metricsTable.voxelFactor)));
            for ff = 1:numel(factors)
                rows = modelRows & metricsTable.voxelFactor == factors(ff);
                plot(metricsTable.iteration(rows), metricsTable.(metricName)(rows), "-o", ...
                    "DisplayName", sprintf("MR %dx", factors(ff)));
            end
        else
            rows = modelRows;
            if groups(gg) == "full_fov"
                label = "Full FOV";
            elseif groups(gg) == "naive"
                label = "Naive truncated";
            else
                label = char(groups(gg));
            end
            plot(metricsTable.iteration(rows), metricsTable.(metricName)(rows), "-o", ...
                "DisplayName", label);
        end
    end
    xlabel("OSEM iteration");
    ylabel(metricName);
    grid on
    legend("Location", "best");
    title(metricName + " vs iteration");
    exportgraphics(fig, fullfile(cfg.outputDir, cfg.experimentName + "_" + metricName + ".pdf"), "ContentType", "vector");
    close(fig);
end
end
