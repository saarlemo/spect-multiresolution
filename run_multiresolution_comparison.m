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
[referenceMetrics, updateMetrics, projectionMetrics] = mr_compare_split_metrics(cfg.metrics);
ownConvergedMetrics = referenceMetrics(lower(referenceMetrics) == "ssim");
fullFovOptions = mr_compare_make_ground_truth_options(baseOptions, cfg);
fullFovOptions = enable_projection_metrics(fullFovOptions, projectionMetrics, "full_fov");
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
[cnrContext, metricConfig] = mr_compare_prepare_cnr_context(cfg, referenceMetrics, baseOptions, fullFovOptions);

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
    'ownConverged', ~isempty(ownConvergedMetrics), ...
    'previousIteration', ~isempty(updateMetrics), ...
    'measurements', ~isempty(projectionMetrics));
iterationVolumes.highResolutionRegion = highRegion;
methodSaveIterations = mr_compare_method_save_iterations(cfg);
iterationVolumes.fullFovSliceImages = struct( ...
    "iterations", double(methodSaveIterations), ...
    "sliceDimension", double(cfg.sliceDimension), ...
    "highResolutionRectangle", [], ...
    "highResolutionSliceIndex", [], ...
    "fullFovSliceIndex", []);
timingTables = {};
timingSummary = table();

fprintf("Running full-FOV model (%d iterations, saved checkpoints)\n", max(methodSaveIterations));
[fullFovPz, fullFovRecPar, fullFovOpt, fullFovTiming, fullFovFp] = mr_compare_reconstruct(fullFovOptions, "full_fov", cfg);
timingTables{end + 1} = fullFovTiming.iterationTiming;
timingSummary = append_timing_summary(timingSummary, fullFovTiming);
results.full_fov.recPar = fullFovRecPar;
results.full_fov.options = fullFovOpt.param;
results.full_fov.timing = fullFovTiming;
iterationVolumes.full_fov.iterations = double(methodSaveIterations);
iterationVolumes.full_fov.volumes = mr_compare_crop_saved_full_fov_iterations( ...
    fullFovPz, methodSaveIterations, baseOptions, fullFovOptions);
if trueReference.enabled
    iterationVolumes.full_fov.referenceVolume = trueReference.highResolutionVolume;
    results.full_fov.referenceVolume = trueReference.highResolutionVolume;
end
fullFovInitial = mr_compare_initial_volume(fullFovOptions, ...
    [fullFovOptions.Nx, fullFovOptions.Ny, fullFovOptions.Nz]);
fullFovInitial = mr_compare_crop_high_resolution_region(fullFovInitial, baseOptions, fullFovOptions);
fullFovConverged = mr_compare_get_saved_iteration_volume( ...
    iterationVolumes.full_fov.volumes, methodSaveIterations, cfg.groundTruthIterations);

for iter = cfg.comparisonIterations(:)'
    fullVol = mr_compare_get_saved_iteration_volume(fullFovPz, methodSaveIterations, iter);
    fullHigh = mr_compare_get_saved_iteration_volume( ...
        iterationVolumes.full_fov.volumes, methodSaveIterations, iter);
    if trueReference.enabled && ~isempty(referenceMetrics)
        rec = mr_compare_metrics(trueReference.highResolutionVolume, fullHigh, "full_fov", iter, NaN, ...
            referenceMetrics, "true_ground_truth", metricConfig);
        records = append_metric_record(records, rec);
    end
    if ~isempty(ownConvergedMetrics)
        rec = mr_compare_metrics(fullFovConverged, fullHigh, "full_fov", iter, NaN, ...
            ownConvergedMetrics, "own_converged", cfg);
        records = append_metric_record(records, rec);
    end
    records = append_previous_iteration_record(records, fullHigh, iterationVolumes.full_fov.volumes, ...
        fullFovInitial, methodSaveIterations, "full_fov", iter, NaN, updateMetrics);
    records = append_projection_metric_record(records, fullFovFp, fullFovOpt, ...
        "full_fov", iter, NaN, projectionMetrics);
    if iter == cfg.slicePlotIteration
        caseVolumes.full_fov = fullHigh;
        results.full_fov.highResolutionVolume = fullHigh;
        results.fullFovReconSlice = mr_compare_full_recon_slice( ...
            fullVol, highRegion, cfg, iter);
    end
end
for iter = methodSaveIterations(:)'
    fullVol = mr_compare_get_saved_iteration_volume(fullFovPz, methodSaveIterations, iter);
    sliceData = mr_compare_full_recon_slice(fullVol, highRegion, cfg, iter);
    iterationVolumes.fullFovSliceImages = append_full_fov_slice_image( ...
        iterationVolumes.fullFovSliceImages, "full_fov", sliceData, methodSaveIterations, iter);
end

fprintf("Running truncated-FOV model (%d iterations, saved checkpoints)\n", max(methodSaveIterations));
naiveOptions = mr_compare_make_naive_options(baseOptions, cfg, highRegion);
naiveOptions = enable_projection_metrics(naiveOptions, projectionMetrics, "naive");
[naivePz, naiveRecPar, naiveOpt, naiveTiming, naiveFp] = mr_compare_reconstruct(naiveOptions, "naive", cfg);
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
naiveConverged = mr_compare_get_saved_iteration_volume( ...
    iterationVolumes.naive.volumes, methodSaveIterations, cfg.groundTruthIterations);

for iter = cfg.comparisonIterations(:)'
    vol = mr_compare_get_saved_iteration_volume(iterationVolumes.naive.volumes, methodSaveIterations, iter);
    if trueReference.enabled && ~isempty(referenceMetrics)
        rec = mr_compare_metrics(trueReference.highResolutionVolume, vol, "naive", iter, NaN, ...
            referenceMetrics, "true_ground_truth", metricConfig);
        records = append_metric_record(records, rec);
    end
    if ~isempty(ownConvergedMetrics)
        rec = mr_compare_metrics(naiveConverged, vol, "naive", iter, NaN, ...
            ownConvergedMetrics, "own_converged", cfg);
        records = append_metric_record(records, rec);
    end
    records = append_previous_iteration_record(records, vol, iterationVolumes.naive.volumes, naiveInitial, ...
        methodSaveIterations, "naive", iter, NaN, updateMetrics);
    records = append_projection_metric_record(records, naiveFp, naiveOpt, ...
        "naive", iter, NaN, projectionMetrics);
    if iter == cfg.slicePlotIteration
        caseVolumes.naive = vol;
        naiveFull = mr_compare_embed_high_resolution_volume(vol, highRegion, fullFovOptions);
        results.fullTruncatedReconSlice = mr_compare_full_recon_slice( ...
            naiveFull, highRegion, cfg, iter);
    end
end
for iter = methodSaveIterations(:)'
    vol = mr_compare_get_saved_iteration_volume(iterationVolumes.naive.volumes, methodSaveIterations, iter);
    naiveFull = mr_compare_embed_high_resolution_volume(vol, highRegion, fullFovOptions);
    sliceData = mr_compare_full_recon_slice(naiveFull, highRegion, cfg, iter);
    iterationVolumes.fullFovSliceImages = append_full_fov_slice_image( ...
        iterationVolumes.fullFovSliceImages, "naive", sliceData, methodSaveIterations, iter);
end

for factor = cfg.multiResolutionVoxelFactors(:)'
    fprintf("Running multiresolution model with %dx voxels (%d iterations, saved checkpoints)\n", ...
        factor, max(methodSaveIterations));
    mrOptions = mr_compare_make_multiresolution_options(baseOptions, cfg, factor);
    mrOptions.storeMultiResolution = true;
    mrOptions = enable_projection_metrics(mrOptions, projectionMetrics, "multiresolution");
    fieldName = sprintf("multires_%dx", factor);
    [mrPz, mrRecPar, mrOpt, mrTiming, mrFp] = mr_compare_reconstruct(mrOptions, fieldName, cfg);
    mrInitial = mr_compare_initial_volume(mrOptions, ...
        [baseOptions.NxOrig, baseOptions.NyOrig, baseOptions.NzOrig]);
    timingTables{end + 1} = mrTiming.iterationTiming; %#ok<AGROW>
    timingSummary = append_timing_summary(timingSummary, mrTiming);
    iterationVolumes.(fieldName).iterations = double(methodSaveIterations);
    iterationVolumes.(fieldName).volumes = mr_compare_stack_saved_iterations(mrPz, methodSaveIterations);
    if trueReference.enabled
        iterationVolumes.(fieldName).referenceVolume = trueReference.highResolutionVolume;
    end
    mrConverged = mr_compare_get_saved_iteration_volume( ...
        iterationVolumes.(fieldName).volumes, methodSaveIterations, cfg.groundTruthIterations);
    for iter = cfg.comparisonIterations(:)'
        mrFull = [];
        mrHigh = mr_compare_get_saved_iteration_volume(iterationVolumes.(fieldName).volumes, methodSaveIterations, iter);
        if trueReference.enabled && ~isempty(referenceMetrics)
            rec = mr_compare_metrics(trueReference.highResolutionVolume, mrHigh, "multiresolution", iter, factor, ...
                referenceMetrics, "true_ground_truth", metricConfig);
            records = append_metric_record(records, rec);
        end
        if ~isempty(ownConvergedMetrics)
            rec = mr_compare_metrics(mrConverged, mrHigh, "multiresolution", iter, factor, ...
                ownConvergedMetrics, "own_converged", cfg);
            records = append_metric_record(records, rec);
        end
        records = append_previous_iteration_record(records, mrHigh, iterationVolumes.(fieldName).volumes, mrInitial, ...
            methodSaveIterations, "multiresolution", iter, factor, updateMetrics);
        records = append_projection_metric_record(records, mrFp, mrOpt, ...
            "multiresolution", iter, factor, projectionMetrics);
        if iter == cfg.slicePlotIteration
            caseVolumes.(sprintf("multires_%dx", factor)) = mrHigh;
            if isempty(mrFull)
                mrFull = mr_compare_assemble_multiresolution_volume( ...
                    mr_compare_get_saved_multiresolution_cell(mrPz, methodSaveIterations, iter), ...
                    mrOpt.param, cfg.visualizeAsConcentration);
            end
            results.fullMultiresReconSlices.(fieldName) = mr_compare_full_recon_slice( ...
                mrFull, highRegion, cfg, iter);
        end
    end
    for iter = methodSaveIterations(:)'
        mrFull = mr_compare_assemble_multiresolution_volume( ...
            mr_compare_get_saved_multiresolution_cell(mrPz, methodSaveIterations, iter), ...
            mrOpt.param, cfg.visualizeAsConcentration);
        sliceData = mr_compare_full_recon_slice(mrFull, highRegion, cfg, iter);
        iterationVolumes.fullFovSliceImages = append_full_fov_slice_image( ...
            iterationVolumes.fullFovSliceImages, fieldName, sliceData, methodSaveIterations, iter);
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

function options = enable_projection_metrics(options, projectionMetrics, caseName)
if isempty(projectionMetrics)
    return
end
if isfield(options, "implementation") && double(options.implementation) ~= 2
    error("mr_compare:LogLikelihoodRequiresImplementation2", ...
        "log_likelihood for %s requires implementation 2 because other storeFP paths may not return predicted counts.", ...
        string(caseName));
end
options.storeFP = true;
end

function timingSummary = append_timing_summary(timingSummary, timing)
row = mr_compare_timing_summary(timing);
if isempty(timingSummary)
    timingSummary = row;
else
    timingSummary = [timingSummary; row];
end
end

function fullFovSliceImages = append_full_fov_slice_image(fullFovSliceImages, fieldName, sliceData, savedIterations, iteration)
frameIndex = find(savedIterations == iteration, 1, "first");
if isempty(frameIndex)
    return
end

fieldName = char(string(fieldName));
if ~isfield(fullFovSliceImages, fieldName) || isempty(fullFovSliceImages.(fieldName))
    fullFovSliceImages.(fieldName) = zeros([size(sliceData.image), numel(savedIterations)], "like", sliceData.image);
end

fullFovSliceImages.(fieldName)(:, :, frameIndex) = sliceData.image;
if isempty(fullFovSliceImages.highResolutionRectangle)
    fullFovSliceImages.highResolutionRectangle = sliceData.highResolutionRectangle;
    fullFovSliceImages.highResolutionSliceIndex = sliceData.highResolutionSliceIndex;
    fullFovSliceImages.fullFovSliceIndex = sliceData.fullFovSliceIndex;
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

function records = append_projection_metric_record(records, forwardProjection, opt, modelName, iteration, factor, projectionMetrics)
if isempty(projectionMetrics)
    return
end

rec = mr_compare_log_likelihood(forwardProjection, opt, modelName, iteration, factor, projectionMetrics);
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
