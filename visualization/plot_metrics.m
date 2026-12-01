function [metrics, plotFiles] = plot_metrics(runFiles, outputDir)
%PLOT_METRICS Combine and plot metrics from individual reconstruction runs.
%   plot_metrics([run_nema_full(), run_nema_2x()])
%   plot_metrics(runFiles, outputDir)

runFiles = string(runFiles(:));
if isempty(runFiles)
    error("mr_compare:NoRunFiles", "Pass at least one reconstruction output file.");
end
if nargin < 2 || strlength(string(outputDir)) == 0
    outputDir = fileparts(runFiles(1));
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
metrics = table();
seen = strings(0, 1);
for ii = 1:numel(runFiles)
    if ~isfile(runFiles(ii))
        error("mr_compare:RunFileNotFound", "Reconstruction file not found: %s", runFiles(ii));
    end
    data = load(runFiles(ii), "metrics", "runInfo");
    if ~isfield(data, "metrics") || ~isfield(data, "runInfo")
        error("mr_compare:RunMetricsMissing", ...
            "File %s has no metrics. Rerun the reconstruction with the current run script.", runFiles(ii));
    end
    info = data.runInfo;
    if ii == 1
        firstInfo = info;
    elseif info.caseName ~= firstInfo.caseName ...
            || ~isequaln(info.referenceVolume, firstInfo.referenceVolume) ...
            || ~isequaln(info.highResolutionRegion, firstInfo.highResolutionRegion) ...
            || ~isequaln(info.mask, firstInfo.mask)
        error("mr_compare:IncompatibleRuns", ...
            "Run files must use the same case, reference volume, ROI geometry, and phantom mask.");
    end
    key = info.model;
    if info.model == "multiresolution"
        key = key + ":" + string(info.voxelFactor);
    end
    if any(seen == key)
        error("mr_compare:DuplicateRun", "More than one output was supplied for %s.", key);
    end
    seen(end + 1) = key; %#ok<AGROW>
    if ii == 1
        metrics = data.metrics;
    else
        metrics = [metrics; data.metrics]; %#ok<AGROW>
    end
end
if upper(string(firstInfo.caseName)) == "XCAT" && ...
        ~ismember("cnr_wall_cavity", string(metrics.Properties.VariableNames))
    error("mr_compare:XcatWallCavityMetricMissing", ...
        "XCAT runs lack wall-to-cavity CNR; recompute image metrics from the checkpoints.");
end
cfg = struct("outputDir", string(outputDir), ...
    "experimentName", upper(firstInfo.caseName), "caseName", upper(firstInfo.caseName), ...
    "metricTimingFigureSize", [270 405], "showPlotTitles", false, ...
    "useLatexInterpreter", true);
writetable(metrics, fullfile(outputDir, cfg.experimentName + "_metrics.csv"));
plotFiles = mr_compare_plot_metrics(metrics, cfg);
end
