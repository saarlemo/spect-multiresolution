function results = run_multiresolution_comparison(cfg)
%RUN_MULTIRESOLUTION_COMPARISON Compare multiresolution EFOV to truncation.
%
% Usage:
%   cfg = mr_compare_config();
%   results = run_multiresolution_comparison(cfg);

if nargin < 1 || isempty(cfg)
    cfg = mr_compare_config();
end

suiteDir = fileparts(mfilename("fullpath"));
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
addpath(genpath(fullfile(repoRoot, "source", "m-files")));
veritonHelperDir = fullfile(repoRoot, "VeritonCT", "codex-output");
if exist(veritonHelperDir, "dir")
    addpath(genpath(veritonHelperDir));
end

if ~exist(cfg.outputDir, "dir")
    mkdir(cfg.outputDir);
end

baseOptions = mr_compare_load_options(cfg);
baseOptions = mr_compare_prepare_base_options(baseOptions);
cfg = mr_compare_finalize_config(cfg);
[referenceMetrics, updateMetrics, fullFovMetrics] = mr_compare_split_metrics(cfg.metrics);
fullFovOptions = mr_compare_make_ground_truth_options(baseOptions, cfg);
highRegion = mr_compare_high_resolution_region(baseOptions, fullFovOptions);
attenuationMapFile = mr_compare_save_attenuation_map(baseOptions, cfg, fullFovOptions, highRegion);
if cfg.stopAfterSavingAttenuationMap
    results = struct( ...
        "config", cfg, ...
        "attenuationMapFile", attenuationMapFile, ...
        "highResolutionRegion", highRegion);
    return
end

trueReference = mr_compare_load_ground_truth(cfg, baseOptions, fullFovOptions);
if trueReference.enabled
    highRegion = trueReference.highResolutionRegion;
elseif ~isempty(referenceMetrics)
    error("Reference metrics %s require cfg.groundTruthFile. The suite no longer reconstructs a full-FOV converged reference.", ...
        strjoin(string(referenceMetrics), ", "));
end
[cnrContext, baseOptions] = mr_compare_prepare_cnr_context(baseOptions, cfg, fullFovMetrics);

results = struct();
results.config = cfg;
results.attenuationMapFile = attenuationMapFile;
results.highResolutionRegion = highRegion;
results.groundTruth = trueReference;
results.cnr = cnrContext;
results.fullMultiresReconSlices = struct();
if trueReference.enabled && ~isempty(trueReference.fullVolume)
    results.fullReconSlice = mr_compare_full_recon_slice( ...
        trueReference.fullVolume, highRegion, cfg, "reference");
end

records = {};
caseVolumes = struct();
iterationVolumes = struct();
iterationVolumes.referenceIteration = "true_ground_truth";
iterationVolumes.referenceComparisons = struct( ...
    'trueGroundTruth', trueReference.enabled, ...
    'previousIteration', ~isempty(updateMetrics));
iterationVolumes.highResolutionRegion = highRegion;
methodSaveIterations = mr_compare_method_save_iterations(cfg);
timingTables = {};
timingSummary = table();

fprintf("Running truncated-FOV model (%d iterations, saved checkpoints)\n", max(methodSaveIterations));
naiveOptions = mr_compare_make_naive_options(baseOptions, cfg);
[naivePz, naiveRecPar, naiveOpt, naiveTiming] = mr_compare_reconstruct(naiveOptions, "naive", cfg);
timingTables{end + 1} = naiveTiming.iterationTiming;
timingSummary = append_timing_summary(timingSummary, naiveTiming);
results.naive.recPar = naiveRecPar;
results.naive.options = naiveOpt.param;
results.naive.timing = naiveTiming;
iterationVolumes.naive.iterations = double(methodSaveIterations);
iterationVolumes.naive.volumes = mr_compare_stack_saved_iterations(naivePz, methodSaveIterations);
if trueReference.enabled
    iterationVolumes.naive.referenceVolume = trueReference.highResolutionVolume;
    results.naive.referenceVolume = trueReference.highResolutionVolume;
end
naiveInitial = mr_compare_initial_volume(naiveOptions, ...
    [baseOptions.NxOrig, baseOptions.NyOrig, baseOptions.NzOrig]);

for iter = cfg.comparisonIterations(:)'
    vol = mr_compare_get_saved_iteration_volume(iterationVolumes.naive.volumes, methodSaveIterations, iter);
    if trueReference.enabled && ~isempty(referenceMetrics)
        rec = mr_compare_metrics(trueReference.highResolutionVolume, vol, "naive", iter, NaN, ...
            referenceMetrics, "true_ground_truth", cfg);
        records = append_metric_record(records, rec);
    end
    records = append_previous_iteration_record(records, vol, iterationVolumes.naive.volumes, naiveInitial, ...
        methodSaveIterations, "naive", iter, NaN, updateMetrics);
    if iter == cfg.slicePlotIteration
        caseVolumes.naive = vol;
    end
end

for factor = cfg.multiResolutionVoxelFactors(:)'
    fprintf("Running multiresolution model with %dx voxels (%d iterations, saved checkpoints)\n", ...
        factor, max(methodSaveIterations));
    mrOptions = mr_compare_make_multiresolution_options(baseOptions, cfg, factor);
    storeFullMrVolumes = cnrContext.enabled ...
        || (isfield(cfg, "saveFullMultiresolutionSlices") && cfg.saveFullMultiresolutionSlices);
    if storeFullMrVolumes
        mrOptions.storeMultiResolution = true;
    end
    fieldName = sprintf("multires_%dx", factor);
    [mrPz, mrRecPar, mrOpt, mrTiming] = mr_compare_reconstruct(mrOptions, fieldName, cfg);
    mrInitial = mr_compare_initial_volume(mrOptions, ...
        [baseOptions.NxOrig, baseOptions.NyOrig, baseOptions.NzOrig]);
    timingTables{end + 1} = mrTiming.iterationTiming; %#ok<AGROW>
    timingSummary = append_timing_summary(timingSummary, mrTiming);
    iterationVolumes.(fieldName).iterations = double(methodSaveIterations);
    iterationVolumes.(fieldName).volumes = mr_compare_stack_saved_iterations(mrPz, methodSaveIterations);
    if trueReference.enabled
        iterationVolumes.(fieldName).referenceVolume = trueReference.highResolutionVolume;
    end
    for iter = cfg.comparisonIterations(:)'
        mrFull = [];
        mrHigh = mr_compare_get_saved_iteration_volume(iterationVolumes.(fieldName).volumes, methodSaveIterations, iter);
        if trueReference.enabled && ~isempty(referenceMetrics)
            rec = mr_compare_metrics(trueReference.highResolutionVolume, mrHigh, "multiresolution", iter, factor, ...
                referenceMetrics, "true_ground_truth", cfg);
            records = append_metric_record(records, rec);
        end
        records = append_previous_iteration_record(records, mrHigh, iterationVolumes.(fieldName).volumes, mrInitial, ...
            methodSaveIterations, "multiresolution", iter, factor, updateMetrics);
        if cnrContext.enabled
            mrFull = mr_compare_assemble_multiresolution_volume( ...
                mr_compare_get_saved_multiresolution_cell(mrPz, methodSaveIterations, iter), ...
                mrOpt.param, cfg.visualizeAsConcentration);
            records = append_full_fov_metric_record(records, mrFull, "multiresolution", iter, factor, ...
                fullFovMetrics, cnrContext);
        end
        if iter == cfg.slicePlotIteration
            caseVolumes.(sprintf("multires_%dx", factor)) = mrHigh;
            if storeFullMrVolumes
                if isempty(mrFull)
                    mrFull = mr_compare_assemble_multiresolution_volume( ...
                        mr_compare_get_saved_multiresolution_cell(mrPz, methodSaveIterations, iter), ...
                        mrOpt.param, cfg.visualizeAsConcentration);
                end
                results.fullMultiresReconSlices.(fieldName) = mr_compare_full_recon_slice( ...
                    mrFull, highRegion, cfg, iter);
            end
        end
    end
    results.(fieldName).recPar = mrRecPar;
    results.(fieldName).options = mrOpt.param;
    results.(fieldName).timing = mrTiming;
    results.(fieldName).highResolutionVolume = caseVolumes.(fieldName);
    if trueReference.enabled
        results.(fieldName).referenceVolume = trueReference.highResolutionVolume;
    end
end

results.metrics = metric_records_to_table(records);
results.metricsFile = "";
results.iterationVolumeFile = "";
results.resultsFile = "";
results.sliceVolumes = caseVolumes;
results.iterationTiming = vertcat(timingTables{:});
results.reconstructionTiming = timingSummary;
results.iterationTimingFile = "";
results.reconstructionTimingFile = "";
results.iterationTimingPlotFile = "";
metricsFile = fullfile(cfg.outputDir, cfg.experimentName + "_metrics.csv");
if ~isempty(results.metrics) && height(results.metrics) > 0
    writetable(results.metrics, metricsFile);
    results.metricsFile = string(metricsFile);
end

if cfg.logIterationTiming
    timingFile = cfg.iterationTimingFile;
    if strlength(string(timingFile)) == 0
        timingFile = fullfile(cfg.outputDir, cfg.experimentName + "_iteration_timing.csv");
    end
    summaryFile = cfg.reconstructionTimingFile;
    if strlength(string(summaryFile)) == 0
        summaryFile = fullfile(cfg.outputDir, cfg.experimentName + "_reconstruction_timing.csv");
    end
    writetable(results.iterationTiming, timingFile);
    writetable(results.reconstructionTiming, summaryFile);
    results.iterationTimingFile = string(timingFile);
    results.reconstructionTimingFile = string(summaryFile);
end

iterationVolumeFile = cfg.highResolutionIterationVolumeFile;
if strlength(string(iterationVolumeFile)) == 0
    iterationVolumeFile = fullfile(cfg.outputDir, cfg.experimentName + "_highres_iterations.mat");
end
save(iterationVolumeFile, "iterationVolumes", "-v7.3");
results.iterationVolumeFile = string(iterationVolumeFile);

resultsFile = fullfile(cfg.outputDir, cfg.experimentName + "_results.mat");
results.resultsFile = string(resultsFile);
save(resultsFile, "results", "-v7.3");

fprintf("Comparison complete. Results written to %s\n", cfg.outputDir);
end

function records = append_metric_record(records, rec)
records{end + 1, 1} = rec;
end

function timingSummary = append_timing_summary(timingSummary, timing)
row = mr_compare_timing_summary(timing);
if isempty(timingSummary)
    timingSummary = row;
else
    timingSummary = [timingSummary; row];
end
end

function records = append_previous_iteration_record(records, currentVolume, savedVolumes, initialVolume, savedIterations, modelName, iteration, factor, updateMetrics)
if isempty(updateMetrics)
    return
end

if iteration <= 1
    previousVolume = initialVolume;
else
    previousIteration = iteration - 1;
    if ~any(savedIterations == previousIteration)
        warning("mr_compare:PreviousIterationUnavailable", ...
            "Skipping previous-iteration comparison for %s iteration %d because iteration %d was not saved.", ...
            string(modelName), iteration, previousIteration);
        return
    end
    previousVolume = mr_compare_get_saved_iteration_volume(savedVolumes, savedIterations, previousIteration);
end

rec = mr_compare_update_metrics(previousVolume, currentVolume, modelName, iteration, factor, updateMetrics);
records = append_metric_record(records, rec);
end

function records = append_full_fov_metric_record(records, volume, modelName, iteration, factor, fullFovMetrics, context)
if isempty(fullFovMetrics) || ~isfield(context, "enabled") || ~context.enabled
    return
end

rec = mr_compare_full_fov_metrics(volume, modelName, iteration, factor, fullFovMetrics, context.metricConfig);
records = append_metric_record(records, rec);
end

function metricsTable = metric_records_to_table(records)
if isempty(records)
    metricsTable = table();
    return
end

allFields = strings(0, 1);
for ii = 1:numel(records)
    allFields = unique([allFields; string(fieldnames(records{ii}))], "stable");
end

template = struct();
for ii = 1:numel(allFields)
    fieldName = char(allFields(ii));
    if is_text_record_field(fieldName)
        template.(fieldName) = "";
    else
        template.(fieldName) = NaN;
    end
end

normalizedRecords = repmat(template, numel(records), 1);
for ii = 1:numel(records)
    recordFields = fieldnames(records{ii});
    for jj = 1:numel(recordFields)
        fieldName = recordFields{jj};
        normalizedRecords(ii).(fieldName) = records{ii}.(fieldName);
    end
end

metricsTable = struct2table(normalizedRecords);
end

function tf = is_text_record_field(fieldName)
tf = any(string(fieldName) == ["referenceType" "model"]);
end
