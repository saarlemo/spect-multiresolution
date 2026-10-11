function plotFiles = mr_compare_plot_metrics(metricsTable, cfg)
%MR_COMPARE_PLOT_METRICS Save metric-vs-iteration plots as PDFs.

plotFiles = strings(0, 1);
if isempty(metricsTable) || height(metricsTable) == 0
    return
end
cfg = plot_defaults(cfg);
interpreter = mr_compare_text_interpreter(cfg);
if ~ismember("referenceType", string(metricsTable.Properties.VariableNames))
    metricsTable.referenceType = repmat("reference", height(metricsTable), 1);
end

metricNames = setdiff(metricsTable.Properties.VariableNames, ...
    ["referenceType" "model" "iteration" "voxelFactor" ...
     "sliceDimension" "sliceIndex"], "stable");
referenceTypes = unique(metricsTable.referenceType, "stable");
for rr = 1:numel(referenceTypes)
    referenceRows = metricsTable.referenceType == referenceTypes(rr);
    for ii = 1:numel(metricNames)
        metricName = metricNames{ii};
        metricRows = referenceRows;
        if mr_compare_metric_plot_class(metricName) == "exclude_truncated_fov"
            metricRows = metricRows & metricsTable.model ~= "truncated";
        end
        metricValues = metricsTable.(metricName)(metricRows);
        if ~any(isfinite(metricValues))
            continue
        end
        if lower(string(metricName)) == "slice_ms_ssim"
            plotFile = plot_slice_ms_ssim_distribution( ...
                metricsTable, metricRows, referenceTypes(rr), cfg, interpreter);
            if strlength(plotFile) > 0
                plotFiles(end + 1, 1) = plotFile; %#ok<AGROW>
            end
            continue
        end
        fig = mr_compare_create_figure(cfg.metricTimingFigureSize);
        hold on
        groups = mr_compare_order_method_names(metricsTable.model(metricRows));
        seriesIndex = 0;
        for gg = 1:numel(groups)
            modelRows = metricRows & metricsTable.model == groups(gg);
            if groups(gg) == "multiresolution"
                factors = sort(unique(metricsTable.voxelFactor(modelRows ...
                    & ~isnan(metricsTable.voxelFactor) ...
                    & isfinite(metricsTable.(metricName)))));
                for ff = 1:numel(factors)
                    rows = modelRows & metricsTable.voxelFactor == factors(ff) ...
                        & isfinite(metricsTable.(metricName));
                    seriesIndex = seriesIndex + 1;
                    plot(metricsTable.iteration(rows), metricsTable.(metricName)(rows), "-", ...
                        "Marker", metric_marker(seriesIndex), ...
                        "DisplayName", sprintf("MR %.15gx", factors(ff)));
                end
            else
                rows = modelRows & isfinite(metricsTable.(metricName));
                if ~any(rows)
                    continue
                end
                if groups(gg) == "full_fov"
                    label = "Full FOV";
                elseif groups(gg) == "truncated"
                    label = "Truncated FOV";
                else
                    label = char(groups(gg));
                end
                seriesIndex = seriesIndex + 1;
                plot(metricsTable.iteration(rows), metricsTable.(metricName)(rows), "-", ...
                    "Marker", metric_marker(seriesIndex), ...
                    "DisplayName", label);
            end
        end
        xlabel("Iteration", "Interpreter", interpreter);
        ylabel(metric_label(metricName), "Interpreter", interpreter);
        if lower(string(metricName)) == "ms_ssim"
            ylim([0 1]);
        elseif use_log_y_axis(metricName)
            set(gca, "YScale", "log");
        end
        grid on
        lgd = legend("Location", "best", "Interpreter", interpreter);
        set(lgd, "Color", "w", "TextColor", "k", "EdgeColor", [0.8 0.8 0.8]);
        mr_compare_apply_axes_text_options(cfg, gca);
        if cfg.showPlotTitles
            title(reference_label(referenceTypes(rr)) + ": " + metric_label(metricName) + " vs iteration", ...
                "Interpreter", interpreter);
        end
        fileName = cfg.experimentName + "_" + referenceTypes(rr) + "_" + metricName + ".pdf";
        plotFile = fullfile(cfg.outputDir, fileName);
        mr_compare_export_figure(fig, plotFile, cfg.metricTimingFigureSize);
        plotFiles(end + 1, 1) = string(plotFile); %#ok<AGROW>
        close(fig);
    end
end
end

function plotFile = plot_slice_ms_ssim_distribution( ...
        metricsTable, metricRows, referenceType, cfg, interpreter)
metricName = "slice_ms_ssim";
metricRows = metricRows & isfinite(metricsTable.(metricName));
series = collect_metric_series(metricsTable, metricRows, metricName);
plotFile = "";
if isempty(series)
    return
end

iterations = sort(unique(metricsTable.iteration(metricRows)));
fig = mr_compare_create_figure(cfg.metricTimingFigureSize);
ax = gca;
hold(ax, "on");
numberOfSeries = numel(series);
if numberOfSeries == 1
    seriesOffsets = 0;
else
    seriesOffsets = linspace(-0.34, 0.34, numberOfSeries);
end
colorOrder = ax.ColorOrder;

for seriesIndex = 1:numberOfSeries
    color = colorOrder(mod(seriesIndex - 1, size(colorOrder, 1)) + 1, :);
    legendAdded = false;
    for iterationIndex = 1:numel(iterations)
        rows = series(seriesIndex).rows ...
            & metricsTable.iteration == iterations(iterationIndex);
        if ~any(rows)
            continue
        end
        values = metricsTable.(metricName)(rows);
        if ismember("sliceIndex", string(metricsTable.Properties.VariableNames))
            sliceIndices = metricsTable.sliceIndex(rows);
        else
            sliceIndices = (1:numel(values))';
        end
        [~, sliceOrder] = sort(sliceIndices);
        jitter = zeros(size(values));
        if numel(values) > 1
            orderedJitter = linspace(-0.018, 0.018, numel(values))';
            jitter(sliceOrder) = orderedJitter;
        end
        xValues = iterationIndex + seriesOffsets(seriesIndex) + jitter;
        if ~legendAdded
            scatter(ax, xValues, values, 24, ...
                "Marker", metric_marker(seriesIndex), ...
                "MarkerEdgeColor", color, ...
                "LineWidth", 0.8, ...
                "DisplayName", series(seriesIndex).label);
            legendAdded = true;
        else
            scatter(ax, xValues, values, 24, ...
                "Marker", metric_marker(seriesIndex), ...
                "MarkerEdgeColor", color, ...
                "LineWidth", 0.8, ...
                "HandleVisibility", "off");
        end
    end
end

xlim(ax, [0.5 numel(iterations) + 0.5]);
xticks(ax, 1:numel(iterations));
xticklabels(ax, string(iterations));
ylim(ax, [0 1]);
xlabel(ax, "Iteration", "Interpreter", interpreter);
ylabel(ax, "Slice-wise MS-SSIM", "Interpreter", interpreter);
grid(ax, "on");
lgd = legend(ax, "Location", "best", "Interpreter", interpreter);
set(lgd, "Color", "w", "TextColor", "k", "EdgeColor", [0.8 0.8 0.8]);
mr_compare_apply_axes_text_options(cfg, ax);
if cfg.showPlotTitles
    title(ax, reference_label(referenceType) + ": slice-wise MS-SSIM by iteration", ...
        "Interpreter", interpreter);
end
fileName = cfg.experimentName + "_" + referenceType + "_slice_ms_ssim.pdf";
plotFile = string(fullfile(cfg.outputDir, fileName));
mr_compare_export_figure(fig, plotFile, cfg.metricTimingFigureSize);
close(fig);
end

function series = collect_metric_series(metricsTable, metricRows, metricName)
series = struct("rows", {}, "label", {});
groups = mr_compare_order_method_names(metricsTable.model(metricRows));
for groupIndex = 1:numel(groups)
    modelRows = metricRows & metricsTable.model == groups(groupIndex);
    if groups(groupIndex) == "multiresolution"
        factors = sort(unique(metricsTable.voxelFactor(modelRows ...
            & isfinite(metricsTable.voxelFactor) ...
            & isfinite(metricsTable.(metricName)))));
        for factorIndex = 1:numel(factors)
            rows = modelRows ...
                & metricsTable.voxelFactor == factors(factorIndex) ...
                & isfinite(metricsTable.(metricName));
            if any(rows)
                series(end + 1).rows = rows; %#ok<AGROW>
                series(end).label = sprintf("MR %.15gx", factors(factorIndex));
            end
        end
    else
        rows = modelRows & isfinite(metricsTable.(metricName));
        if any(rows)
            series(end + 1).rows = rows; %#ok<AGROW>
            series(end).label = method_label(groups(groupIndex));
        end
    end
end
end

function label = method_label(methodName)
methodName = string(methodName);
if methodName == "full_fov"
    label = "Full FOV";
elseif methodName == "truncated"
    label = "Truncated FOV";
else
    label = char(methodName);
end
end

function marker = metric_marker(seriesIndex)
markers = ["o" "s" "^" "d" "v" ">" "<" "p" "h" "x" "+" "*"];
marker = char(markers(mod(seriesIndex - 1, numel(markers)) + 1));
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

function tf = use_log_y_axis(metricName)
tf = any(lower(string(metricName)) == ["rmse" "nrmse" "update_norm" "relative_update_norm" ...
    "update_rmse" "relative_update_rmse"]);
end

function label = metric_label(metricName)
metricName = string(metricName);
if metricName == "update_norm"
    label = "Update norm";
elseif metricName == "relative_update_norm"
    label = "Relative update norm";
elseif metricName == "update_rmse"
    label = "Update RMSE";
elseif metricName == "relative_update_rmse"
    label = "Relative update RMSE";
elseif metricName == "cnr"
    label = "CNR";
elseif metricName == "signal_cv"
    label = "Signal coefficient of variation (ratio)";
elseif metricName == "ms_ssim"
    label = "MS-SSIM";
elseif metricName == "slice_ms_ssim"
    label = "Slice-wise MS-SSIM";
elseif metricName == "log_likelihood"
    label = "Poisson log-likelihood";
else
    label = metricName;
end
end

function label = reference_label(referenceType)
referenceType = string(referenceType);
if referenceType == "true_ground_truth"
    label = "True ground truth";
elseif referenceType == "previous_iteration"
    label = "Previous iteration";
elseif referenceType == "measurements"
    label = "Measurements";
else
    label = strrep(referenceType, "_", " ");
end
end
