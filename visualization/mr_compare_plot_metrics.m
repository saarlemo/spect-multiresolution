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
metricNames = metricNames(ismember(lower(string(metricNames)), ...
    ["log_likelihood" "ms_ssim" "cnr_wall_cavity" "cnr" "cnr_hot" "cnr_cold"]));
isXcat = isfield(cfg, "caseName") && upper(string(cfg.caseName)) == "XCAT";
if isXcat
    metricNames = metricNames(~ismember(lower(string(metricNames)), ["cnr" "cnr_hot" "cnr_cold"]));
elseif any(ismember(lower(string(metricNames)), ["cnr_hot", "cnr_cold"]))
    metricNames = metricNames(~ismember(lower(string(metricNames)), ["cnr_hot", "cnr_cold"]));
    metricNames{end + 1} = 'cnr_combined';
end
referenceTypes = unique(metricsTable.referenceType, "stable");
for rr = 1:numel(referenceTypes)
    referenceRows = metricsTable.referenceType == referenceTypes(rr);
    for ii = 1:numel(metricNames)
        metricName = metricNames{ii};
        if strcmp(metricName, 'cnr_combined')
            plotFile = plot_combined_cnr(metricsTable, referenceRows, referenceTypes(rr), cfg, interpreter);
            if strlength(plotFile) > 0
                plotFiles(end + 1, 1) = plotFile; %#ok<AGROW>
            end
            continue
        end
        metricRows = referenceRows;
        if mr_compare_metric_plot_class(metricName) == "exclude_truncated_fov"
            metricRows = metricRows & metricsTable.model ~= "truncated";
        end
        metricValues = metricsTable.(metricName)(metricRows);
        if ~any(isfinite(metricValues))
            continue
        end
        fig = mr_compare_create_figure(cfg.metricTimingFigureSize);
        hold on
        groups = mr_compare_order_method_names(metricsTable.model(metricRows));
        ax = gca;
        colorOrder = ax.ColorOrder;
        allFactors = available_factors(metricsTable);
        for gg = 1:numel(groups)
            modelRows = metricRows & metricsTable.model == groups(gg);
            if groups(gg) == "multiresolution"
                factors = sort(unique(metricsTable.voxelFactor(modelRows ...
                    & ~isnan(metricsTable.voxelFactor) ...
                    & isfinite(metricsTable.(metricName)))));
                for ff = 1:numel(factors)
                    rows = modelRows & metricsTable.voxelFactor == factors(ff) ...
                        & isfinite(metricsTable.(metricName));
                    colorIndex = method_color_index(groups(gg), factors(ff), allFactors);
                    plot(metricsTable.iteration(rows), metricsTable.(metricName)(rows), "-", ...
                        "Color", colorOrder(mod(colorIndex - 1, size(colorOrder, 1)) + 1, :), ...
                        "Marker", metric_marker(colorIndex), ...
                        "DisplayName", sprintf("MR %.15gx", factors(ff)));
                end
            else
                rows = modelRows & isfinite(metricsTable.(metricName));
                if ~any(rows)
                    continue
                end
                if groups(gg) == "full_fov"
                    label = "Full image volume";
                elseif groups(gg) == "truncated"
                    label = "Truncated image volume";
                else
                    label = char(groups(gg));
                end
                colorIndex = method_color_index(groups(gg), NaN, allFactors);
                plot(metricsTable.iteration(rows), metricsTable.(metricName)(rows), "-", ...
                    "Color", colorOrder(mod(colorIndex - 1, size(colorOrder, 1)) + 1, :), ...
                    "Marker", metric_marker(colorIndex), ...
                    "DisplayName", label);
            end
        end
        xlabel("Iteration", "Interpreter", interpreter);
        ylabel(metric_label(metricName, cfg), "Interpreter", interpreter);
        if lower(string(metricName)) == "ms_ssim"
            ylim([0 1]);
        end
        grid on
        lgd = legend("Location", "best", "Interpreter", interpreter);
        set(lgd, "Color", "w", "TextColor", "k", "EdgeColor", [0.8 0.8 0.8]);
        mr_compare_apply_axes_text_options(cfg, gca);
        if cfg.showPlotTitles
            title(reference_label(referenceTypes(rr)) + ": " + metric_label(metricName, cfg) + " vs iteration", ...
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

function plotFile = plot_combined_cnr(metricsTable, referenceRows, referenceType, cfg, interpreter)
% Use method colors and markers consistently across both sphere types.
fields = ["cnr_hot", "cnr_cold"];
available = ismember(fields, string(metricsTable.Properties.VariableNames));
hasData = false;
for ii = find(available)
    hasData = hasData || any(isfinite(metricsTable.(fields(ii))(referenceRows)));
end
plotFile = "";
if ~hasData, return; end

fig = mr_compare_create_figure(cfg.metricTimingFigureSize);
ax = gca;
% Give the two-column legend enough width for visibly dashed line keys.
ax.Position(1) = 0.152;
ax.Position(3) = 0.98 - ax.Position(1);
hold(ax, "on");
colors = ax.ColorOrder;
factors = available_factors(metricsTable);
groups = mr_compare_order_method_names(metricsTable.model(referenceRows));
for gg = 1:numel(groups)
    modelRows = referenceRows & metricsTable.model == groups(gg);
    if groups(gg) == "multiresolution"
        groupFactors = sort(unique(metricsTable.voxelFactor(modelRows & isfinite(metricsTable.voxelFactor))));
        for ff = 1:numel(groupFactors)
            rows = modelRows & metricsTable.voxelFactor == groupFactors(ff);
            colorIndex = method_color_index(groups(gg), groupFactors(ff), factors);
            plot_cnr_method(ax, metricsTable, rows, colorIndex, colors, ...
                sprintf("MR %.15gx", groupFactors(ff)), fields, available);
        end
    else
        if groups(gg) == "full_fov"
            label = "Full image volume";
        elseif groups(gg) == "truncated"
            label = "Truncated image volume";
        else
            label = char(groups(gg));
        end
        colorIndex = method_color_index(groups(gg), NaN, factors);
        plot_cnr_method(ax, metricsTable, modelRows, colorIndex, colors, label, fields, available);
    end
end
xlabel(ax, "Iteration", "Interpreter", interpreter);
ylabel(ax, "CNR", "Interpreter", interpreter);
grid(ax, "on");
legendLines = flipud(findall(ax, "Type", "line", "HandleVisibility", "on"));
expectedLabels = ["Full image volume", "MR 1x", "MR 2x", "MR 4x", "MR 8x", "Truncated image volume"];
hotKey = plot(ax, NaN, NaN, "-", "Color", "k", "DisplayName", "Hot");
coldKey = plot(ax, NaN, NaN, "--", "Color", "k", "DisplayName", "Cold");
if numel(legendLines) == 6 && isequal(string({legendLines.DisplayName}), expectedLabels)
    % MATLAB fills legend columns vertically; put the line-style keys in
    % the remaining two slots while keeping the methods in reading order.
    legendLines = [legendLines([1 3 5 6]); legendLines([2 4]); hotKey; coldKey];
else
    legendLines = [legendLines; hotKey; coldKey];
end
lgd = legend(ax, legendLines, "Location", "best", "NumColumns", 2, ...
    "FontSize", 9, "Interpreter", interpreter);
lgd.ItemTokenSize = [16 10];
set(lgd, "Color", "w", "TextColor", "k", "EdgeColor", [0.8 0.8 0.8]);
mr_compare_apply_axes_text_options(cfg, ax);
place_cnr_legend(ax, lgd, metricsTable, referenceRows);
if cfg.showPlotTitles
    title(ax, reference_label(referenceType) + ": CNR vs iteration", "Interpreter", interpreter);
end
plotFile = string(fullfile(cfg.outputDir, cfg.experimentName + "_" + referenceType + "_cnr.pdf"));
mr_compare_export_figure(fig, plotFile, cfg.metricTimingFigureSize);
close(fig);
end

function place_cnr_legend(ax, lgd, metricsTable, referenceRows)
% Place the legend inside the axes while minimizing covered line segments.
drawnow;
ax.Units = "normalized";
lgd.Units = "normalized";
a = ax.Position;
l = lgd.Position;
w = l(3) / a(3);
h = l(4) / a(4);
if w >= 1 || h >= 1, return; end
xl = ax.XLim;
yl = ax.YLim;
lines = findall(ax, "Type", "line");
hot = [];
cold = [];
if ismember("cnr_hot", string(metricsTable.Properties.VariableNames))
    v = metricsTable.cnr_hot(referenceRows & metricsTable.model ~= "truncated");
    hot = v(isfinite(v));
end
if ismember("cnr_cold", string(metricsTable.Properties.VariableNames))
    v = metricsTable.cnr_cold(referenceRows);
    cold = v(isfinite(v));
end
if isempty(hot) || isempty(cold)
    target = 0.5;
else
    target = ((min(hot) + max(cold)) / 2 - yl(1)) / diff(yl);
end
margin = 0.002;
xCandidates = linspace(margin, 1 - w - margin, 11);
yCandidates = linspace(margin, 1 - h - margin, 101);
best = [Inf Inf Inf];
bestPosition = [xCandidates(1), yCandidates(1)];
for x = xCandidates
    xRange = xl(1) + [x, x + w] * diff(xl);
    samples = cell(numel(lines), 1);
    for ii = 1:numel(lines)
        xData = double(lines(ii).XData(:));
        yData = double(lines(ii).YData(:));
        if numel(xData) < 2 || any(~isfinite(xData)) || any(~isfinite(yData)), continue; end
        left = max(min(xData), xRange(1));
        right = min(max(xData), xRange(2));
        if left > right, continue; end
        xQuery = linspace(left, right, 100);
        samples{ii} = (interp1(xData, yData, xQuery) - yl(1)) / diff(yl);
    end
    for y = yCandidates
        touched = 0;
        covered = 0;
        for ii = 1:numel(samples)
            inside = samples{ii} >= y - margin & samples{ii} <= y + h + margin;
            touched = touched + any(inside);
            covered = covered + nnz(inside);
        end
        score = [touched, covered, abs(y + h / 2 - target)];
        if score(1) < best(1) || ...
                (score(1) == best(1) && score(2) < best(2)) || ...
                (score(1) == best(1) && score(2) == best(2) && score(3) < best(3))
            best = score;
            bestPosition = [x y];
        end
    end
end
lgd.Position = [a(1) + bestPosition(1) * a(3), ...
    a(2) + bestPosition(2) * a(4), l(3), l(4)];
end

function plot_cnr_method(ax, metricsTable, modelRows, colorIndex, colors, label, fields, available)
lineStyles = ["-", "--"];
legendAdded = false;
for ii = find(available)
    rows = modelRows & isfinite(metricsTable.(fields(ii)));
    if ~any(rows), continue; end
    [iterations, order] = sort(metricsTable.iteration(rows));
    values = metricsTable.(fields(ii))(rows);
    line = plot(ax, iterations, values(order), lineStyles(ii), ...
        "Color", colors(mod(colorIndex - 1, size(colors, 1)) + 1, :), ...
        "Marker", metric_marker(colorIndex), "DisplayName", label);
    if legendAdded
        line.HandleVisibility = "off";
    else
        legendAdded = true;
    end
end
end

function marker = metric_marker(seriesIndex)
markers = ["o" "s" "^" "d" "v" ">" "<" "p" "h" "x" "+" "*"];
marker = char(markers(mod(seriesIndex - 1, numel(markers)) + 1));
end

function factors = available_factors(metricsTable)
rows = metricsTable.model == "multiresolution" ...
    & isfinite(metricsTable.voxelFactor) & metricsTable.voxelFactor > 0;
factors = sort(unique(metricsTable.voxelFactor(rows)));
end

function index = method_color_index(methodName, factor, factors)
methodName = string(methodName);
if methodName == "full_fov"
    index = 1;
elseif methodName == "truncated"
    index = numel(factors) + 2;
elseif methodName == "multiresolution"
    factorIndex = find(factors == factor, 1, "first");
    if isempty(factorIndex)
        index = numel(factors) + 1;
    else
        index = factorIndex + 1;
    end
else
    index = numel(factors) + 2;
end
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
    cfg.metricTimingFigureSize = [270 405];
end
cfg.metricTimingFigureSize = double(cfg.metricTimingFigureSize);
if isscalar(cfg.metricTimingFigureSize)
    cfg.metricTimingFigureSize = [cfg.metricTimingFigureSize cfg.metricTimingFigureSize];
end
end

function label = metric_label(metricName, cfg)
if isfield(cfg, "caseName") && upper(string(cfg.caseName)) == "XCAT"
    if string(metricName) == "cnr_wall_cavity", label = "LV wall-to-cavity CNR"; return; end
end
switch string(metricName)
    case "cnr_hot"
        label = "Hot sphere CNR";
    case "cnr_cold"
        label = "Cold sphere CNR";
    case "ms_ssim"
        label = "MS-SSIM";
    case "log_likelihood"
        label = "Poisson log-likelihood";
    otherwise
        label = string(metricName);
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
