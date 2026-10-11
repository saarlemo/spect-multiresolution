function results = mr_compare_recompute_metrics(resultsFile, metrics)
%MR_COMPARE_RECOMPUTE_METRICS Recompute metrics from saved checkpoints.
%
% Usage:
%   results = mr_compare_recompute_metrics("experiment_results.mat");
%   results = mr_compare_recompute_metrics("experiment_results.mat", ...
%       ["ms_ssim", "rmse", "cnr", "signal_cv"]);
%
% Image-domain and update metrics are recomputed from saved checkpoints.
% Full-data log-likelihood values are saved during reconstruction after
% reprojecting each checkpoint image across every measurement subset.

arguments
    resultsFile (1, 1) string
    metrics = string.empty(1, 0)
end

setup_multiresolution_comparison();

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
[referenceMetrics, updateMetrics, projectionMetrics, sliceMetrics] = ...
    mr_compare_split_metrics(cfg.metrics);

iterationVolumeFile = resolve_iteration_volume_file(results, resultsFile, cfg);
loadedIterations = load(iterationVolumeFile, "iterationVolumes");
if ~isfield(loadedIterations, "iterationVolumes")
    error("mr_compare:InvalidIterationVolumeFile", ...
        "Expected a struct named 'iterationVolumes' in %s.", iterationVolumeFile);
end
iterationVolumes = loadedIterations.iterationVolumes;

[trueReference, metricConfig] = saved_reference_context( ...
    results, [referenceMetrics sliceMetrics]);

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

        if trueReference.enabled
            newRecords = mr_compare_reference_metric_records( ...
                trueReference.highResolutionVolume, currentVolume, ...
                modelName, iteration, factor, referenceMetrics, ...
                sliceMetrics, metricConfig);
            records = [records; newRecords]; %#ok<AGROW>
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

records = append_recomputed_projection_records( ...
    records, iterationVolumes, caseNames, cfg, projectionMetrics);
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
needsRoiMasks = any(ismember(lower(string(referenceMetrics)), ["cnr" "signal_cv"]));
if needsRoiMasks
    if ~isfield(results, "cnr") || ~isstruct(results.cnr) ...
            || ~isfield(results.cnr, "metricConfig") ...
            || isempty(fieldnames(results.cnr.metricConfig))
        error("mr_compare:SavedCnrMasksRequired", ...
            "CNR and signal CV recomputation require the ROI masks saved in results.cnr.metricConfig.");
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
        token = regexp(fieldName, "^multires_([0-9pem]+)x$", "tokens", "once");
        if isempty(token)
            error("mr_compare:InvalidSavedCaseName", ...
                "Cannot determine voxel factor from saved case '%s'.", fieldName);
        end
        modelName = "multiresolution";
        factorToken = strrep(token{1}, "p", ".");
        factorToken = strrep(factorToken, "em", "e-");
        factor = str2double(factorToken);
        if ~isfinite(factor) || factor <= 0
            error("mr_compare:InvalidSavedCaseName", ...
                "Cannot determine a positive voxel factor from saved case '%s'.", fieldName);
        end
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
            "Iteration-1 update metrics for '%s' require initialVolume.", ...
            fieldName);
    end
    previousVolume = caseData.initialVolume;
    return
end
previousVolume = get_checkpoint( ...
    caseData.volumes, savedIterations, iteration - 1, fieldName);
end

function records = append_recomputed_projection_records( ...
        records, iterationVolumes, caseNames, cfg, projectionMetrics)
if isempty(projectionMetrics)
    return
end

for ii = 1:numel(caseNames)
    fieldName = caseNames(ii);
    caseData = iterationVolumes.(fieldName);
    if ~isfield(caseData, "logLikelihoodIterations") ...
            || ~isfield(caseData, "logLikelihoodValues") ...
            || isempty(caseData.logLikelihoodIterations) ...
            || numel(caseData.logLikelihoodIterations) ~= numel(caseData.logLikelihoodValues)
        error("mr_compare:FullDataLikelihoodUnavailable", ...
            "Cannot recompute full-data log_likelihood for '%s': this results file lacks " + ...
            "same-checkpoint likelihood values. Rerun the reconstruction with log_likelihood enabled.", ...
            fieldName);
    end
end

for ii = 1:numel(caseNames)
    fieldName = caseNames(ii);
    [modelName, factor] = case_metadata(fieldName);
    caseData = iterationVolumes.(fieldName);
    for iteration = cfg.comparisonIterations(:)'
        position = find(double(caseData.logLikelihoodIterations(:)) == iteration, 1, "first");
        if isempty(position)
            error("mr_compare:FullDataLikelihoodCheckpointUnavailable", ...
                "No saved full-data log_likelihood for '%s' at iteration %d.", ...
                fieldName, iteration);
        end
        rec = struct( ...
            "referenceType", "measurements", ...
            "model", string(modelName), ...
            "iteration", double(iteration), ...
            "voxelFactor", double(factor));
        for metric = projectionMetrics(:)'
            switch lower(string(metric))
                case "log_likelihood"
                    rec.log_likelihood = double(caseData.logLikelihoodValues(position));
            end
        end
        records{end + 1, 1} = rec; %#ok<AGROW>
    end
end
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
