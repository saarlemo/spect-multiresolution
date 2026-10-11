function results = run_multiresolution_comparison(cfg)
%RUN_MULTIRESOLUTION_COMPARISON Compare multiresolution EFOV to truncation.
%
% Usage:
%   cfg = mr_compare_config();
%   results = run_multiresolution_comparison(cfg);

if nargin < 1 || isempty(cfg)
    cfg = mr_compare_config();
end

setup_multiresolution_comparison();
cfg = mr_compare_finalize_config(cfg);

if ~cfg.stopAfterSavingAttenuationMap
    if strlength(string(cfg.groundTruthFile)) == 0
        error("mr_compare:GroundTruthRequired", ...
            "Set cfg.groundTruthFile before reconstruction. Set cfg.stopAfterSavingAttenuationMap=true only when creating the attenuation-map template.");
    end
    if ~isfile(cfg.groundTruthFile)
        error("mr_compare:GroundTruthFileNotFound", ...
            "Ground-truth file does not exist: %s", string(cfg.groundTruthFile));
    end
end

if ~exist(cfg.outputDir, "dir")
    mkdir(cfg.outputDir);
end

baseOptions = mr_compare_load_options(cfg);
baseOptions = mr_compare_prepare_base_options(baseOptions);
[referenceMetrics, updateMetrics, projectionMetrics, sliceMetrics] = ...
    mr_compare_split_metrics(cfg.metrics);
fullFovOptions = mr_compare_make_full_fov_options(baseOptions, cfg);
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
[baseOptions, projectionCalibration] = mr_compare_projection_calibration( ...
    baseOptions, fullFovOptions, trueReference);
fullFovOptions = mr_compare_make_full_fov_options(baseOptions, cfg);
fullFovOptions = enable_projection_metrics(fullFovOptions, projectionMetrics, "full_fov");
highRegion = trueReference.highResolutionRegion;
[cnrContext, metricConfig] = mr_compare_prepare_cnr_context(cfg, referenceMetrics, baseOptions, fullFovOptions);

results = struct();
results.config = cfg;
if cfg.multiResolutionOnly
    results.runMode = "multiresolution_only";
else
    results.runMode = "full_comparison";
end
results.projectionCalibration = projectionCalibration;
results.attenuationMapFile = attenuationMapFile;
results.highResolutionRegion = highRegion;
results.groundTruth = trueReference;
results.cnr = cnrContext;
results.fullMultiresReconSlices = struct();
fprintf("Projection calibration: gain %.9g, net measured %.9g counts, " + ...
    "ground-truth activity %.9g MBq\n", ...
    projectionCalibration.gain, projectionCalibration.netMeasuredCounts, ...
    projectionCalibration.groundTruthTotalActivityMBq);
if trueReference.enabled && ~isempty(trueReference.fullVolume)
    results.fullReconSlice = mr_compare_full_recon_slice( ...
        trueReference.fullVolume, highRegion, cfg, "reference");
end

records = {};
caseVolumes = struct();
iterationVolumes = struct();
activeUnknownTables = {};
iterationVolumes.referenceIteration = "true_ground_truth";
iterationVolumes.referenceComparisons = struct( ...
    'trueGroundTruth', trueReference.enabled, ...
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

if cfg.multiResolutionOnly
    fprintf("MR-only mode: skipping full-FOV and truncated-FOV reconstructions\n");
else
    fprintf("Running full-FOV model (%d iterations, saved checkpoints)\n", max(methodSaveIterations));
    [fullFovPz, fullFovRecPar, fullFovOpt, fullFovTiming, fullFovFp] = mr_compare_reconstruct(fullFovOptions, "full_fov", cfg);
    timingTables{end + 1} = fullFovTiming.iterationTiming;
    timingSummary = append_timing_summary(timingSummary, fullFovTiming);
    results.full_fov.recPar = fullFovRecPar;
    results.full_fov.options = fullFovOpt.param;
    results.full_fov.timing = fullFovTiming;
    results.full_fov.activeUnknowns = mr_compare_active_unknowns( ...
        fullFovOpt, "full_fov", NaN);
    activeUnknownTables{end + 1, 1} = results.full_fov.activeUnknowns;
    print_active_unknown_summary(results.full_fov.activeUnknowns, "full_fov");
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
    iterationVolumes.full_fov.initialVolume = fullFovInitial;

    for iter = cfg.comparisonIterations(:)'
        fullVol = mr_compare_get_saved_iteration_volume(fullFovPz, methodSaveIterations, iter);
        fullHigh = mr_compare_get_saved_iteration_volume( ...
            iterationVolumes.full_fov.volumes, methodSaveIterations, iter);
        if trueReference.enabled
            newRecords = mr_compare_reference_metric_records( ...
                trueReference.highResolutionVolume, fullHigh, ...
                "full_fov", iter, NaN, referenceMetrics, sliceMetrics, metricConfig);
            records = [records; newRecords]; %#ok<AGROW>
        end
        records = append_previous_iteration_record(records, fullHigh, iterationVolumes.full_fov.volumes, ...
            fullFovInitial, methodSaveIterations, "full_fov", iter, NaN, updateMetrics);
        [records, projectionRec] = append_projection_metric_record(records, ...
            fullFovOpt, fullVol, fullFovOptions, "full_fov", iter, NaN, projectionMetrics);
        iterationVolumes = store_projection_metric(iterationVolumes, "full_fov", projectionRec);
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
    truncatedOptions = mr_compare_make_truncated_options(baseOptions, cfg, highRegion);
    truncatedOptions = enable_projection_metrics(truncatedOptions, projectionMetrics, "truncated");
    [truncatedPz, truncatedRecPar, truncatedOpt, truncatedTiming, truncatedFp] = ...
        mr_compare_reconstruct(truncatedOptions, "truncated", cfg);
    timingTables{end + 1} = truncatedTiming.iterationTiming;
    timingSummary = append_timing_summary(timingSummary, truncatedTiming);
    results.truncated.recPar = truncatedRecPar;
    results.truncated.options = truncatedOpt.param;
    results.truncated.timing = truncatedTiming;
    results.truncated.activeUnknowns = mr_compare_active_unknowns( ...
        truncatedOpt, "truncated", NaN);
    activeUnknownTables{end + 1, 1} = results.truncated.activeUnknowns;
    print_active_unknown_summary(results.truncated.activeUnknowns, "truncated");
    iterationVolumes.truncated.iterations = double(methodSaveIterations);
    iterationVolumes.truncated.volumes = mr_compare_stack_saved_iterations(truncatedPz, methodSaveIterations);
    if trueReference.enabled
        iterationVolumes.truncated.referenceVolume = trueReference.highResolutionVolume;
        results.truncated.referenceVolume = trueReference.highResolutionVolume;
    end
    truncatedInitial = mr_compare_initial_volume(truncatedOptions, ...
        [baseOptions.NxOrig, baseOptions.NyOrig, baseOptions.NzOrig]);
    iterationVolumes.truncated.initialVolume = truncatedInitial;

    for iter = cfg.comparisonIterations(:)'
        vol = mr_compare_get_saved_iteration_volume(iterationVolumes.truncated.volumes, methodSaveIterations, iter);
        if trueReference.enabled
            newRecords = mr_compare_reference_metric_records( ...
                trueReference.highResolutionVolume, vol, ...
                "truncated", iter, NaN, referenceMetrics, sliceMetrics, metricConfig);
            records = [records; newRecords]; %#ok<AGROW>
        end
        records = append_previous_iteration_record(records, vol, iterationVolumes.truncated.volumes, truncatedInitial, ...
            methodSaveIterations, "truncated", iter, NaN, updateMetrics);
        [records, projectionRec] = append_projection_metric_record(records, ...
            truncatedOpt, vol, truncatedOptions, "truncated", iter, NaN, projectionMetrics);
        iterationVolumes = store_projection_metric(iterationVolumes, "truncated", projectionRec);
        if iter == cfg.slicePlotIteration
            caseVolumes.truncated = vol;
            truncatedFull = mr_compare_embed_high_resolution_volume(vol, highRegion, fullFovOptions);
            results.fullTruncatedReconSlice = mr_compare_full_recon_slice( ...
                truncatedFull, highRegion, cfg, iter);
        end
    end
    for iter = methodSaveIterations(:)'
        vol = mr_compare_get_saved_iteration_volume(iterationVolumes.truncated.volumes, methodSaveIterations, iter);
        truncatedFull = mr_compare_embed_high_resolution_volume(vol, highRegion, fullFovOptions);
        sliceData = mr_compare_full_recon_slice(truncatedFull, highRegion, cfg, iter);
        iterationVolumes.fullFovSliceImages = append_full_fov_slice_image( ...
            iterationVolumes.fullFovSliceImages, "truncated", sliceData, methodSaveIterations, iter);
    end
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
    iterationVolumes.(fieldName).initialVolume = mrInitial;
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
        if ~isempty(projectionMetrics)
            mrModel = mr_compare_get_saved_multiresolution_cell(mrPz, methodSaveIterations, iter);
            [records, projectionRec] = append_projection_metric_record(records, ...
                mrOpt, mrModel, mrOptions, "multiresolution", iter, factor, projectionMetrics);
            iterationVolumes = store_projection_metric(iterationVolumes, fieldName, projectionRec);
        end
        if trueReference.enabled
            newRecords = mr_compare_reference_metric_records( ...
                trueReference.highResolutionVolume, mrHigh, ...
                "multiresolution", iter, factor, referenceMetrics, sliceMetrics, metricConfig);
            records = [records; newRecords]; %#ok<AGROW>
        end
        records = append_previous_iteration_record(records, mrHigh, iterationVolumes.(fieldName).volumes, mrInitial, ...
            methodSaveIterations, "multiresolution", iter, factor, updateMetrics);
        if iter == cfg.slicePlotIteration
            caseVolumes.(sprintf("multires_%dx", factor)) = mrHigh;
            if isempty(mrFull)
                mrFull = mr_compare_assemble_multiresolution_volume( ...
                    mr_compare_get_saved_multiresolution_cell(mrPz, methodSaveIterations, iter), ...
                    mrOpt.param);
            end
            results.fullMultiresReconSlices.(fieldName) = mr_compare_full_recon_slice( ...
                mrFull, highRegion, cfg, iter);
        end
    end
    for iter = methodSaveIterations(:)'
        mrFull = mr_compare_assemble_multiresolution_volume( ...
            mr_compare_get_saved_multiresolution_cell(mrPz, methodSaveIterations, iter), ...
            mrOpt.param);
        sliceData = mr_compare_full_recon_slice(mrFull, highRegion, cfg, iter);
        iterationVolumes.fullFovSliceImages = append_full_fov_slice_image( ...
            iterationVolumes.fullFovSliceImages, fieldName, sliceData, methodSaveIterations, iter);
    end
    results.(fieldName).recPar = mrRecPar;
    results.(fieldName).options = mrOpt.param;
    results.(fieldName).timing = mrTiming;
    results.(fieldName).activeUnknowns = mr_compare_active_unknowns( ...
        mrOpt, "multiresolution", factor);
    activeUnknownTables{end + 1, 1} = results.(fieldName).activeUnknowns; %#ok<AGROW>
    print_active_unknown_summary(results.(fieldName).activeUnknowns, fieldName);
    results.(fieldName).highResolutionVolume = caseVolumes.(fieldName);
    if trueReference.enabled
        results.(fieldName).referenceVolume = trueReference.highResolutionVolume;
    end
end

results.metrics = mr_compare_metric_records_to_table(records);
results.metricsFile = "";
results.iterationVolumeFile = "";
results.resultsFile = "";
results.sliceVolumes = caseVolumes;
results.iterationTiming = vertcat(timingTables{:});
results.reconstructionTiming = timingSummary;
results.activeUnknowns = vertcat(activeUnknownTables{:});
results.activeUnknownsFile = "";
results.iterationTimingFile = "";
results.reconstructionTimingFile = "";
results.iterationTimingPlotFile = "";
metricsFile = fullfile(cfg.outputDir, cfg.experimentName + "_metrics.csv");
if ~isempty(results.metrics) && height(results.metrics) > 0
    writetable(results.metrics, metricsFile);
    results.metricsFile = string(metricsFile);
end

activeUnknownsFile = fullfile(cfg.outputDir, cfg.experimentName + "_active_unknowns.csv");
writetable(results.activeUnknowns, activeUnknownsFile);
results.activeUnknownsFile = string(activeUnknownsFile);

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
        "Full-data log_likelihood for %s currently requires implementation 2.", ...
        string(caseName));
end
% The suite recomputes each checkpoint's projections from one fixed image.
% Saving every OSEM subset projection would store mixed-state values and use
% substantially more disk space.
options.storeFP = false;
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

function [records, rec] = append_projection_metric_record( ...
        records, projector, image, sourceOptions, modelName, iteration, factor, projectionMetrics)
rec = [];
if isempty(projectionMetrics)
    return
end

rec = mr_compare_projected_log_likelihood( ...
    projector, image, modelName, iteration, factor, projectionMetrics, sourceOptions);
records = append_metric_record(records, rec);
end

function iterationVolumes = store_projection_metric(iterationVolumes, fieldName, rec)
if isempty(rec)
    return
end
if ~isfield(iterationVolumes.(fieldName), "logLikelihoodIterations")
    iterationVolumes.(fieldName).logLikelihoodIterations = zeros(0, 1);
    iterationVolumes.(fieldName).logLikelihoodValues = zeros(0, 1);
end
iterationVolumes.(fieldName).logLikelihoodIterations(end + 1, 1) = rec.iteration;
iterationVolumes.(fieldName).logLikelihoodValues(end + 1, 1) = rec.log_likelihood;
end

function print_active_unknown_summary(report, caseName)
partitions = unique(report.partition, "stable");
for partition = partitions(:)'
    rows = report.partition == partition;
    firstRow = find(rows, 1, "first");
    fprintf("Active unknowns for %s partition %d: %.0f / %.0f\n", ...
        string(caseName), partition, ...
        report.methodActiveVoxels(firstRow), report.methodTotalVoxels(firstRow));
    partitionRows = find(rows);
    for row = partitionRows(:)'
        fprintf("  volume %d (%s): %.0f / %.0f\n", ...
            report.volumeIndex(row), report.volumeRole(row), ...
            report.activeVoxels(row), report.totalVoxels(row));
    end
end
end
