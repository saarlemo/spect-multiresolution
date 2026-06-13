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

if ~exist(cfg.outputDir, "dir")
    mkdir(cfg.outputDir);
end

baseOptions = mr_compare_load_options(cfg);
baseOptions = mr_compare_prepare_base_options(baseOptions);
cfg = mr_compare_finalize_config(cfg);

fprintf("Running full-FOV high-resolution ground truth (%d iterations)\n", cfg.groundTruthIterations);
gtOptions = mr_compare_make_ground_truth_options(baseOptions, cfg);
[gtPz, gtRecPar, gtOpt, gtTiming] = mr_compare_reconstruct(gtOptions, "full_fov", cfg);
gtSaveIterations = mr_compare_ground_truth_save_iterations(cfg);
gtFull = mr_compare_get_saved_iteration_volume(gtPz, gtSaveIterations, cfg.groundTruthIterations);
[gtHigh, highRegion] = mr_compare_crop_high_resolution_region(gtFull, baseOptions, gtOpt.param);

timingTables = {gtTiming.iterationTiming};
timingSummary = mr_compare_timing_summary(gtTiming);

results = struct();
results.config = cfg;
results.highResolutionRegion = highRegion;
results.groundTruth.recPar = gtRecPar;
results.groundTruth.options = gtOpt.param;
results.groundTruth.highResolutionVolume = gtHigh;
results.groundTruth.timing = gtTiming;

records = [];
caseVolumes = struct();
iterationVolumes = struct();
iterationVolumes.referenceIteration = double(cfg.groundTruthIterations);
iterationVolumes.referenceComparisons = struct( ...
    'ownConverged', logical(cfg.saveOwnConvergedComparison), ...
    'fullFovConverged', logical(cfg.saveFullFovConvergedComparison));
iterationVolumes.highResolutionRegion = highRegion;
iterationVolumes.full_fov.iterations = double(gtSaveIterations);
iterationVolumes.full_fov.volumes = mr_compare_crop_saved_full_fov_iterations(gtPz, gtSaveIterations, baseOptions, gtOpt.param);
iterationVolumes.full_fov.referenceVolume = gtHigh;
caseVolumes.full_fov = mr_compare_get_saved_iteration_volume(iterationVolumes.full_fov.volumes, gtSaveIterations, cfg.slicePlotIteration);
methodSaveIterations = mr_compare_method_save_iterations(cfg);

if cfg.includeFullFovConvergence
    fullFovCompareIterations = cfg.comparisonIterations(cfg.comparisonIterations <= cfg.groundTruthIterations);
    for iter = fullFovCompareIterations(:)'
        vol = mr_compare_get_saved_iteration_volume(iterationVolumes.full_fov.volumes, gtSaveIterations, iter);
        if cfg.saveOwnConvergedComparison
            rec = mr_compare_metrics(gtHigh, vol, "full_fov", iter, NaN, cfg.metrics, "own_converged");
            records = [records; rec]; %#ok<AGROW>
        end
        if cfg.saveFullFovConvergedComparison
            rec = mr_compare_metrics(gtHigh, vol, "full_fov", iter, NaN, cfg.metrics, "full_fov_converged");
            records = [records; rec]; %#ok<AGROW>
        end
    end
end

fprintf("Running naive truncated model (%d iterations, saved checkpoints)\n", max(methodSaveIterations));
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

for iter = cfg.comparisonIterations(:)'
    vol = mr_compare_get_saved_iteration_volume(iterationVolumes.naive.volumes, methodSaveIterations, iter);
    if cfg.saveOwnConvergedComparison
        rec = mr_compare_metrics(naiveReference, vol, "naive", iter, NaN, cfg.metrics, "own_converged");
        records = [records; rec]; %#ok<AGROW>
    end
    if cfg.saveFullFovConvergedComparison
        rec = mr_compare_metrics(gtHigh, vol, "naive", iter, NaN, cfg.metrics, "full_fov_converged");
        records = [records; rec]; %#ok<AGROW>
    end
    if iter == cfg.slicePlotIteration
        caseVolumes.naive = vol;
    end
end

for factor = cfg.multiResolutionVoxelFactors(:)'
    fprintf("Running multiresolution model with %dx voxels (%d iterations, saved checkpoints)\n", ...
        factor, max(methodSaveIterations));
    mrOptions = mr_compare_make_multiresolution_options(baseOptions, cfg, factor);
    fieldName = sprintf("multires_%dx", factor);
    [mrPz, mrRecPar, mrOpt, mrTiming] = mr_compare_reconstruct(mrOptions, fieldName, cfg);
    timingTables{end + 1} = mrTiming.iterationTiming; %#ok<AGROW>
    timingSummary = [timingSummary; mr_compare_timing_summary(mrTiming)]; %#ok<AGROW>
    iterationVolumes.(fieldName).iterations = double(methodSaveIterations);
    iterationVolumes.(fieldName).volumes = mr_compare_stack_saved_iterations(mrPz, methodSaveIterations);
    mrReference = mr_compare_get_saved_iteration_volume(iterationVolumes.(fieldName).volumes, methodSaveIterations, cfg.groundTruthIterations);
    iterationVolumes.(fieldName).referenceVolume = mrReference;
    iterationVolumes.(fieldName).ownReferenceVolume = mrReference;
    iterationVolumes.(fieldName).fullFovReferenceVolume = gtHigh;
    for iter = cfg.comparisonIterations(:)'
        mrHigh = mr_compare_get_saved_iteration_volume(iterationVolumes.(fieldName).volumes, methodSaveIterations, iter);
        if cfg.saveOwnConvergedComparison
            rec = mr_compare_metrics(mrReference, mrHigh, "multiresolution", iter, factor, cfg.metrics, "own_converged");
            records = [records; rec]; %#ok<AGROW>
        end
        if cfg.saveFullFovConvergedComparison
            rec = mr_compare_metrics(gtHigh, mrHigh, "multiresolution", iter, factor, cfg.metrics, "full_fov_converged");
            records = [records; rec]; %#ok<AGROW>
        end
        if iter == cfg.slicePlotIteration
            caseVolumes.(sprintf("multires_%dx", factor)) = mrHigh;
            if iscell(mrPz) && isfield(cfg, "saveFullMultiresolutionSlices") && cfg.saveFullMultiresolutionSlices
                assembled = mr_compare_assemble_multiresolution_volume(mrPz, mrOpt.param, cfg.visualizeAsConcentration);
                caseVolumes.(sprintf("multires_%dx_full", factor)) = assembled;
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

if isempty(records)
    results.metrics = table();
else
    results.metrics = struct2table(records);
end
results.metricsFile = "";
results.iterationVolumeFile = "";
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
    if cfg.plotIterationTiming
        results.iterationTimingPlotFile = mr_compare_plot_timing(results.iterationTiming, cfg);
    end
end

if cfg.saveHighResolutionIterationVolumes
    iterationVolumeFile = cfg.highResolutionIterationVolumeFile;
    if strlength(string(iterationVolumeFile)) == 0
        iterationVolumeFile = fullfile(cfg.outputDir, cfg.experimentName + "_highres_iterations.mat");
    end
    save(iterationVolumeFile, "iterationVolumes", "-v7.3");
    results.iterationVolumeFile = string(iterationVolumeFile);
end

mr_compare_plot_metrics(results.metrics, cfg);
mr_compare_save_slices(gtHigh, caseVolumes, cfg);

save(fullfile(cfg.outputDir, cfg.experimentName + "_results.mat"), "results", "-v7.3");

fprintf("Comparison complete. Results written to %s\n", cfg.outputDir);
end
