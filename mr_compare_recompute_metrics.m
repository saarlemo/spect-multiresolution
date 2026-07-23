function results = mr_compare_recompute_metrics(resultsFile, metrics)
%MR_COMPARE_RECOMPUTE_METRICS Recompute metrics from saved checkpoints.
%
% Usage:
%   results = mr_compare_recompute_metrics("experiment_results.mat");
%   results = mr_compare_recompute_metrics("experiment_results.mat", ...
%       ["ms_ssim", "rmse", "cnr"]);
%
% Image-domain, update, and measurement-domain log-likelihood metrics are
% recomputed without running a reconstruction when the checkpoint MAT file
% contains stored forward projections. Results from older runs retain their
% existing log-likelihood rows because those files lack the projections.

arguments
    resultsFile (1, 1) string
    metrics = string.empty(1, 0)
end

if ~isfile(resultsFile)
    error("mr_compare:ResultsFileNotFound", ...
        "Results file does not exist: %s", resultsFile);
end

loaded = load(resultsFile, "results");
if ~isfield(loaded, "results") || ~isstruct(loaded.results)
    error("mr_compare:InvalidResultsFile", ...
        "Expected a struct named 'results' in %s.", resultsFile);
end
results = loaded.results;
if ~isfield(results, "config") || ~isstruct(results.config)
    error("mr_compare:InvalidResultsFile", ...
        "The saved results do not contain results.config.");
end

cfg = results.config;
if ~isempty(metrics)
    cfg.metrics = string(metrics);
end
cfg = mr_compare_finalize_config(cfg);
results.config = cfg;
[referenceMetrics, updateMetrics, projectionMetrics] = mr_compare_split_metrics(cfg.metrics);

iterationVolumeFile = resolve_iteration_volume_file(results, resultsFile, cfg);
fileVariables = whos("-file", iterationVolumeFile);
availableVariables = string({fileVariables.name});
if ~isempty(projectionMetrics) && any(availableVariables == "forwardProjections")
    loadedIterations = load(iterationVolumeFile, "iterationVolumes", "forwardProjections");
else
    loadedIterations = load(iterationVolumeFile, "iterationVolumes");
end
if ~isfield(loadedIterations, "iterationVolumes")
    error("mr_compare:InvalidIterationVolumeFile", ...
        "Expected a struct named 'iterationVolumes' in %s.", iterationVolumeFile);
end
iterationVolumes = loadedIterations.iterationVolumes;
forwardProjections = struct();
if isfield(loadedIterations, "forwardProjections") ...
        && isstruct(loadedIterations.forwardProjections)
    forwardProjections = loadedIterations.forwardProjections;
end

[trueReference, metricConfig] = saved_reference_context(results, referenceMetrics);

records = {};
caseNames = saved_case_names(iterationVolumes);
[results, activeUnknownReport] = collect_saved_active_unknowns(results, caseNames);
for ii = 1:numel(caseNames)
    fieldName = caseNames(ii);
    [modelName, factor] = case_metadata(fieldName);
    caseData = iterationVolumes.(fieldName);
    validate_case_data(caseData, fieldName);

    savedIterations = double(caseData.iterations(:)');

    for iteration = cfg.comparisonIterations(:)'
        currentVolume = get_checkpoint( ...
            caseData.volumes, savedIterations, iteration, fieldName);

        if trueReference.enabled && ~isempty(referenceMetrics)
            rec = mr_compare_metrics( ...
                trueReference.highResolutionVolume, currentVolume, ...
                modelName, iteration, factor, referenceMetrics, ...
                "true_ground_truth", metricConfig);
            records{end + 1, 1} = rec; %#ok<AGROW>
        end
        if ~isempty(updateMetrics)
            previousVolume = previous_checkpoint( ...
                caseData, savedIterations, iteration, fieldName);
            rec = mr_compare_update_metrics( ...
                previousVolume, currentVolume, modelName, iteration, ...
                factor, updateMetrics);
            records{end + 1, 1} = rec; %#ok<AGROW>
        end
    end
end

[records, projectionMetricsRecomputed] = append_recomputed_projection_records( ...
    records, results, forwardProjections, caseNames, cfg, projectionMetrics);
if ~projectionMetricsRecomputed
    records = append_saved_projection_records(records, results, projectionMetrics);
end
results.metrics = mr_compare_metric_records_to_table(records);
results.iterationVolumeFile = string(iterationVolumeFile);
if ~isempty(activeUnknownReport)
    results.activeUnknowns = activeUnknownReport;
    activeUnknownsFile = fullfile( ...
        fileparts(resultsFile), string(cfg.experimentName) + "_active_unknowns.csv");
    writetable(activeUnknownReport, activeUnknownsFile);
    results.activeUnknownsFile = string(activeUnknownsFile);
end

metricsFile = resolve_metrics_file(results, resultsFile, cfg);
if ~isempty(results.metrics) && height(results.metrics) > 0
    writetable(results.metrics, metricsFile);
    results.metricsFile = string(metricsFile);
else
    results.metricsFile = "";
end

results.resultsFile = string(resultsFile);
save(resultsFile, "results", "-v7.3");
fprintf("Metrics recomputed from saved checkpoints and written to %s\n", resultsFile);
end

function fileName = resolve_iteration_volume_file(results, resultsFile, cfg)
fileName = "";
if isfield(results, "iterationVolumeFile")
    fileName = string(results.iterationVolumeFile);
end
if strlength(fileName) > 0 && isfile(fileName)
    return
end

resultsDir = fileparts(resultsFile);
candidates = strings(0, 1);
if strlength(fileName) > 0
    [~, baseName, extension] = fileparts(fileName);
    candidates(end + 1) = fullfile(resultsDir, baseName + extension);
end
if isfield(cfg, "experimentName")
    candidates(end + 1) = fullfile( ... %#ok<AGROW>
        resultsDir, string(cfg.experimentName) + "_highres_iterations.mat");
end

for candidate = candidates(:)'
    if isfile(candidate)
        fileName = candidate;
        return
    end
end

error("mr_compare:IterationVolumeFileNotFound", ...
    "Could not find the saved high-resolution checkpoint MAT file. " + ...
    "The results file alone contains only selected slice volumes; keep its " + ...
    "referenced iteration-volume file beside it.");
end

function [reference, metricConfig] = saved_reference_context(results, referenceMetrics)
reference = struct("enabled", false, "highResolutionVolume", []);
if isfield(results, "groundTruth") && isstruct(results.groundTruth)
    reference = results.groundTruth;
end

if ~isempty(referenceMetrics)
    if ~isfield(reference, "enabled") || ~reference.enabled ...
            || ~isfield(reference, "highResolutionVolume") ...
            || isempty(reference.highResolutionVolume)
        error("mr_compare:SavedGroundTruthRequired", ...
            "Reference metrics %s require a saved high-resolution ground truth.", ...
            strjoin(string(referenceMetrics), ", "));
    end
end

metricConfig = results.config;
if any(lower(string(referenceMetrics)) == "cnr")
    if ~isfield(results, "cnr") || ~isstruct(results.cnr) ...
            || ~isfield(results.cnr, "metricConfig") ...
            || isempty(fieldnames(results.cnr.metricConfig))
        error("mr_compare:SavedCnrMasksRequired", ...
            "CNR recomputation requires the CNR masks saved in results.cnr.metricConfig.");
    end
    maskFields = fieldnames(results.cnr.metricConfig);
    for ii = 1:numel(maskFields)
        metricConfig.(maskFields{ii}) = results.cnr.metricConfig.(maskFields{ii});
    end
end
end

function [results, report] = collect_saved_active_unknowns(results, caseNames)
reports = cell(numel(caseNames), 1);
for ii = 1:numel(caseNames)
    fieldName = caseNames(ii);
    if ~isfield(results, fieldName) || ~isfield(results.(fieldName), "options")
        report = table();
        return
    end
    [modelName, factor] = case_metadata(fieldName);
    reports{ii} = mr_compare_active_unknowns( ...
        results.(fieldName).options, modelName, factor);
    results.(fieldName).activeUnknowns = reports{ii};
end
report = vertcat(reports{:});
end

function names = saved_case_names(iterationVolumes)
allNames = string(fieldnames(iterationVolumes));
isCase = ismember(allNames, ["full_fov" "truncated"]) ...
    | startsWith(allNames, "multires_");
names = allNames(isCase);
if isempty(names)
    error("mr_compare:NoSavedReconstructionCases", ...
        "The iteration-volume file contains no reconstruction checkpoint cases.");
end
end

function [modelName, factor] = case_metadata(fieldName)
switch fieldName
    case "full_fov"
        modelName = "full_fov";
        factor = NaN;
    case "truncated"
        modelName = "truncated";
        factor = NaN;
    otherwise
        token = regexp(fieldName, "^multires_([0-9.]+)x$", "tokens", "once");
        if isempty(token)
            error("mr_compare:InvalidSavedCaseName", ...
                "Cannot determine voxel factor from saved case '%s'.", fieldName);
        end
        modelName = "multiresolution";
        factor = str2double(token{1});
end
end

function validate_case_data(caseData, fieldName)
if ~isstruct(caseData) || ~isfield(caseData, "iterations") ...
        || ~isfield(caseData, "volumes")
    error("mr_compare:InvalidSavedCase", ...
        "Saved case '%s' must contain iterations and volumes.", fieldName);
end
end

function volume = get_checkpoint(volumes, savedIterations, iteration, fieldName)
if ~any(savedIterations == iteration)
    error("mr_compare:CheckpointUnavailable", ...
        "Saved case '%s' does not contain iteration %d.", ...
        fieldName, iteration);
end
volume = mr_compare_get_saved_iteration_volume( ...
    volumes, savedIterations, iteration);
end

function previousVolume = previous_checkpoint(caseData, savedIterations, iteration, fieldName)
if iteration == 1
    if ~isfield(caseData, "initialVolume") || isempty(caseData.initialVolume)
        error("mr_compare:InitialVolumeUnavailable", ...
            "Iteration-1 update metrics for '%s' require initialVolume. " + ...
            "This field is saved by current suite versions but is absent " + ...
            "from this older checkpoint file.", fieldName);
    end
    previousVolume = caseData.initialVolume;
    return
end
previousVolume = get_checkpoint( ...
    caseData.volumes, savedIterations, iteration - 1, fieldName);
end

function [records, recomputed] = append_recomputed_projection_records( ...
        records, results, forwardProjections, caseNames, cfg, projectionMetrics)
recomputed = isempty(projectionMetrics);
if recomputed
    return
end

for ii = 1:numel(caseNames)
    fieldName = caseNames(ii);
    if ~isfield(forwardProjections, fieldName) ...
            || ~isstruct(forwardProjections.(fieldName)) ...
            || ~isfield(forwardProjections.(fieldName), "values") ...
            || isempty(forwardProjections.(fieldName).values) ...
            || ~isfield(results, fieldName) ...
            || ~isfield(results.(fieldName), "options")
        recomputed = false;
        return
    end
end

for ii = 1:numel(caseNames)
    fieldName = caseNames(ii);
    projectionData = forwardProjections.(fieldName);
    [modelName, factor] = case_metadata(fieldName);
    projectionOptions = struct("param", results.(fieldName).options);
    if isfield(projectionData, "nMeas") && ~isempty(projectionData.nMeas)
        projectionOptions.nMeas = projectionData.nMeas;
    end
    for iteration = cfg.comparisonIterations(:)'
        rec = mr_compare_log_likelihood( ...
            projectionData.values, projectionOptions, ...
            modelName, iteration, factor, projectionMetrics);
        records{end + 1, 1} = rec; %#ok<AGROW>
    end
end
recomputed = true;
end

function records = append_saved_projection_records(records, results, projectionMetrics)
if isempty(projectionMetrics)
    return
end
if ~isfield(results, "metrics") || ~istable(results.metrics) ...
        || isempty(results.metrics)
    error("mr_compare:ProjectionMetricsUnavailable", ...
        "Measurement-domain metrics cannot be recomputed from image " + ...
        "checkpoints, and no saved metric rows are available.");
end

savedMetrics = results.metrics;
variableNames = string(savedMetrics.Properties.VariableNames);
if ~ismember("referenceType", variableNames)
    error("mr_compare:ProjectionMetricsUnavailable", ...
        "Saved metrics do not identify measurement-domain rows.");
end
rows = string(savedMetrics.referenceType) == "measurements";
if ~any(rows)
    error("mr_compare:ProjectionMetricsUnavailable", ...
        "Measurement-domain metrics cannot be recomputed from image " + ...
        "checkpoints, and the results contain no saved measurement rows.");
end

for metric = projectionMetrics(:)'
    metricName = char(metric);
    if ~ismember(metricName, variableNames)
        error("mr_compare:ProjectionMetricsUnavailable", ...
            "Saved results do not contain measurement metric '%s'.", metric);
    end
end

savedRows = savedMetrics(rows, :);
for ii = 1:height(savedRows)
    rec = struct( ...
        "referenceType", "measurements", ...
        "model", string(savedRows.model(ii)), ...
        "iteration", double(savedRows.iteration(ii)), ...
        "voxelFactor", double(savedRows.voxelFactor(ii)));
    for metric = projectionMetrics(:)'
        metricName = char(metric);
        rec.(metricName) = double(savedRows.(metricName)(ii));
    end
    records{end + 1, 1} = rec; %#ok<AGROW>
end
warning("mr_compare:ProjectionMetricsRetained", ...
    "Measurement-domain metrics cannot be recomputed from saved image " + ...
    "checkpoints; retained their existing values from the results file.");
end

function metricsFile = resolve_metrics_file(results, resultsFile, cfg)
metricsFile = "";
if isfield(results, "metricsFile")
    metricsFile = string(results.metricsFile);
end
if strlength(metricsFile) > 0
    metricsDir = fileparts(metricsFile);
    if strlength(metricsDir) == 0 || isfolder(metricsDir)
        return
    end
end
resultsDir = fileparts(resultsFile);
metricsFile = fullfile(resultsDir, string(cfg.experimentName) + "_metrics.csv");
end
