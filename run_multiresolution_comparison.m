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
[cnrContext, baseOptions] = mr_compare_prepare_cnr_context(baseOptions, cfg, fullFovMetrics);

fprintf("Running full-FOV high-resolution ground truth (%d iterations)\n", cfg.groundTruthIterations);
gtOptions = mr_compare_make_ground_truth_options(baseOptions, cfg);
[gtPz, gtRecPar, gtOpt, gtTiming] = mr_compare_reconstruct(gtOptions, "full_fov", cfg);
gtSaveIterations = mr_compare_ground_truth_save_iterations(cfg);
gtFull = mr_compare_get_saved_iteration_volume(gtPz, gtSaveIterations, cfg.groundTruthIterations);
[gtHigh, highRegion] = mr_compare_crop_high_resolution_region(gtFull, baseOptions, gtOpt.param);
fullFovInitial = mr_compare_initial_volume(gtOptions, [gtOptions.Nx, gtOptions.Ny, gtOptions.Nz]);
fullFovInitialHigh = mr_compare_crop_high_resolution_region(fullFovInitial, baseOptions, gtOptions);

timingTables = {gtTiming.iterationTiming};
timingSummary = mr_compare_timing_summary(gtTiming);

results = struct();
results.config = cfg;
results.highResolutionRegion = highRegion;
results.groundTruth.recPar = gtRecPar;
results.groundTruth.options = gtOpt.param;
results.groundTruth.highResolutionVolume = gtHigh;
results.groundTruth.timing = gtTiming;
results.cnr = cnrContext;
results.fullMultiresReconSlices = struct();

records = {};
caseVolumes = struct();
iterationVolumes = struct();
iterationVolumes.referenceIteration = double(cfg.groundTruthIterations);
iterationVolumes.referenceComparisons = struct( ...
    'ownConverged', logical(cfg.saveOwnConvergedComparison), ...
    'fullFovConverged', logical(cfg.saveFullFovConvergedComparison), ...
    'previousIteration', ~isempty(updateMetrics));
iterationVolumes.highResolutionRegion = highRegion;
iterationVolumes.full_fov.iterations = double(gtSaveIterations);
iterationVolumes.full_fov.volumes = mr_compare_crop_saved_full_fov_iterations(gtPz, gtSaveIterations, baseOptions, gtOpt.param);
iterationVolumes.full_fov.referenceVolume = gtHigh;
caseVolumes.full_fov = mr_compare_get_saved_iteration_volume(iterationVolumes.full_fov.volumes, gtSaveIterations, cfg.slicePlotIteration);
fullReconVolume = mr_compare_get_saved_iteration_volume(gtPz, gtSaveIterations, cfg.slicePlotIteration);
results.fullReconSlice = mr_compare_full_recon_slice(fullReconVolume, highRegion, cfg, cfg.slicePlotIteration);
methodSaveIterations = mr_compare_method_save_iterations(cfg);

if cfg.includeFullFovConvergence
    fullFovCompareIterations = cfg.comparisonIterations(cfg.comparisonIterations <= cfg.groundTruthIterations);
    for iter = fullFovCompareIterations(:)'
        vol = mr_compare_get_saved_iteration_volume(iterationVolumes.full_fov.volumes, gtSaveIterations, iter);
        if cfg.saveOwnConvergedComparison && ~isempty(referenceMetrics)
            rec = mr_compare_metrics(gtHigh, vol, "full_fov", iter, NaN, referenceMetrics, "own_converged", cfg);
            records = append_metric_record(records, rec);
        end
        if cfg.saveFullFovConvergedComparison && ~isempty(referenceMetrics)
            rec = mr_compare_metrics(gtHigh, vol, "full_fov", iter, NaN, referenceMetrics, "full_fov_converged", cfg);
            records = append_metric_record(records, rec);
        end
        records = append_previous_iteration_record(records, vol, iterationVolumes.full_fov.volumes, fullFovInitialHigh, ...
            gtSaveIterations, "full_fov", iter, NaN, updateMetrics);
        if cnrContext.enabled
            fullVol = mr_compare_get_saved_iteration_volume(gtPz, gtSaveIterations, iter);
            records = append_full_fov_metric_record(records, fullVol, "full_fov", iter, NaN, fullFovMetrics, cnrContext);
        end
    end
end

fprintf("Running truncated-FOV model (%d iterations, saved checkpoints)\n", max(methodSaveIterations));
naiveOptions = mr_compare_make_naive_options(baseOptions, cfg);
[naivePz, naiveRecPar, naiveOpt, naiveTiming] = mr_compare_reconstruct(naiveOptions, "naive", cfg);
timingTables{end + 1} = naiveTiming.iterationTiming;
timingSummary = [timingSummary; mr_compare_timing_summary(naiveTiming)];
results.naive.recPar = naiveRecPar;
results.naive.options = naiveOpt.param;
results.naive.timing = naiveTiming;
iterationVolumes.naive.iterations = double(methodSaveIterations);
iterationVolumes.naive.volumes = mr_compare_stack_saved_iterations(naivePz, methodSaveIterations);
naiveReference = mr_compare_get_saved_iteration_volume(iterationVolumes.naive.volumes, methodSaveIterations, cfg.groundTruthIterations);
iterationVolumes.naive.referenceVolume = naiveReference;
iterationVolumes.naive.ownReferenceVolume = naiveReference;
iterationVolumes.naive.fullFovReferenceVolume = gtHigh;
results.naive.referenceVolume = naiveReference;
results.naive.ownReferenceVolume = naiveReference;
results.naive.fullFovReferenceVolume = gtHigh;
naiveInitial = mr_compare_initial_volume(naiveOptions, ...
    [baseOptions.NxOrig, baseOptions.NyOrig, baseOptions.NzOrig]);

for iter = cfg.comparisonIterations(:)'
    vol = mr_compare_get_saved_iteration_volume(iterationVolumes.naive.volumes, methodSaveIterations, iter);
    if cfg.saveOwnConvergedComparison && ~isempty(referenceMetrics)
        rec = mr_compare_metrics(naiveReference, vol, "naive", iter, NaN, referenceMetrics, "own_converged", cfg);
        records = append_metric_record(records, rec);
    end
    if cfg.saveFullFovConvergedComparison && ~isempty(referenceMetrics)
        rec = mr_compare_metrics(gtHigh, vol, "naive", iter, NaN, referenceMetrics, "full_fov_converged", cfg);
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
    timingSummary = [timingSummary; mr_compare_timing_summary(mrTiming)]; %#ok<AGROW>
    iterationVolumes.(fieldName).iterations = double(methodSaveIterations);
    iterationVolumes.(fieldName).volumes = mr_compare_stack_saved_iterations(mrPz, methodSaveIterations);
    mrReference = mr_compare_get_saved_iteration_volume(iterationVolumes.(fieldName).volumes, methodSaveIterations, cfg.groundTruthIterations);
    iterationVolumes.(fieldName).referenceVolume = mrReference;
    iterationVolumes.(fieldName).ownReferenceVolume = mrReference;
    iterationVolumes.(fieldName).fullFovReferenceVolume = gtHigh;
    for iter = cfg.comparisonIterations(:)'
        mrFull = [];
        mrHigh = mr_compare_get_saved_iteration_volume(iterationVolumes.(fieldName).volumes, methodSaveIterations, iter);
        if cfg.saveOwnConvergedComparison && ~isempty(referenceMetrics)
            rec = mr_compare_metrics(mrReference, mrHigh, "multiresolution", iter, factor, referenceMetrics, "own_converged", cfg);
            records = append_metric_record(records, rec);
        end
        if cfg.saveFullFovConvergedComparison && ~isempty(referenceMetrics)
            rec = mr_compare_metrics(gtHigh, mrHigh, "multiresolution", iter, factor, referenceMetrics, "full_fov_converged", cfg);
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
    results.(fieldName).referenceVolume = mrReference;
    results.(fieldName).ownReferenceVolume = mrReference;
    results.(fieldName).fullFovReferenceVolume = gtHigh;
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
