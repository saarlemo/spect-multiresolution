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
    ["referenceType" "model" "iteration" "voxelFactor"], "stable");
referenceTypes = unique(metricsTable.referenceType, "stable");
for rr = 1:numel(referenceTypes)
    referenceRows = metricsTable.referenceType == referenceTypes(rr);
    for ii = 1:numel(metricNames)
        metricName = metricNames{ii};
        metricValues = metricsTable.(metricName)(referenceRows);
        if ~any(isfinite(metricValues))
            continue
        end
        fig = mr_compare_create_figure(cfg.metricTimingFigureSize);
        hold on
        groups = unique(metricsTable.model(referenceRows), "stable");
        seriesIndex = 0;
        for gg = 1:numel(groups)
            modelRows = referenceRows & metricsTable.model == groups(gg);
            if groups(gg) == "multiresolution"
                factors = unique(metricsTable.voxelFactor(modelRows & ~isnan(metricsTable.voxelFactor) ...
                    & isfinite(metricsTable.(metricName))));
                for ff = 1:numel(factors)
                    rows = modelRows & metricsTable.voxelFactor == factors(ff) ...
                        & isfinite(metricsTable.(metricName));
                    seriesIndex = seriesIndex + 1;
                    plot(metricsTable.iteration(rows), metricsTable.(metricName)(rows), "-", ...
                        "Marker", metric_marker(seriesIndex), ...
                        "DisplayName", sprintf("MR %dx", factors(ff)));
                end
            else
                rows = modelRows & isfinite(metricsTable.(metricName));
                if ~any(rows)
                    continue
                end
                if groups(gg) == "full_fov"
                    label = "Full FOV";
                elseif groups(gg) == "naive"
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
        if use_log_y_axis(metricName)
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
elseif metricName == "ssim"
    label = "SSIM";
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
elseif referenceType == "own_converged"
    label = "Own converged reference";
elseif referenceType == "full_fov_converged"
    label = "Full-FOV converged reference";
elseif referenceType == "previous_iteration"
    label = "Previous iteration";
elseif referenceType == "measurements"
    label = "Measurements";
else
    label = strrep(referenceType, "_", " ");
end
end
