function plotFiles = mr_compare_plot_results(resultsInput, cfgOverrides)
%MR_COMPARE_PLOT_RESULTS Generate all plots from saved comparison results.
%
% Usage:
%   plotFiles = mr_compare_plot_results(results)
%   plotFiles = mr_compare_plot_results("MultiResComparisonResults/multires_vs_truncated_results.mat")
%   plotFiles = mr_compare_plot_results(results, struct("sliceClim", [0 700]))

if nargin < 2
    cfgOverrides = struct();
end

setup_multiresolution_comparison();

results = load_results(resultsInput);
cfg = results.config;
cfg = apply_overrides(cfg, cfgOverrides);
cfg = apply_plot_defaults(cfg);
if ~exist(cfg.outputDir, "dir")
    mkdir(cfg.outputDir);
end

plotFiles = struct();
plotFiles.metrics = mr_compare_plot_metrics(results.metrics, cfg);
plotFiles.timing = "";
if isfield(cfg, "logIterationTiming") && cfg.logIterationTiming ...
        && isfield(cfg, "plotIterationTiming") && cfg.plotIterationTiming ...
        && isfield(results, "iterationTiming")
    plotFiles.timing = mr_compare_plot_timing(results.iterationTiming, cfg);
end

[caseVolumes, contextSlices] = get_slice_volumes(results, cfg);
referenceHigh = [];
if isfield(results, "groundTruth") && isfield(results.groundTruth, "enabled") ...
        && results.groundTruth.enabled && isfield(results.groundTruth, "highResolutionVolume")
    referenceHigh = results.groundTruth.highResolutionVolume;
end
plotFiles.slices = mr_compare_save_slices(referenceHigh, caseVolumes, cfg);
plotFiles.fullRecon = "";
if isfield(results, "fullReconSlice")
    plotFiles.fullRecon = mr_compare_save_full_recon_slice(results.fullReconSlice, cfg, "full_recon", ...
        "Ground truth full FOV");
end
plotFiles.fullFovRecon = "";
fullFovReconSlice = context_slice_or_result(contextSlices, "fullFov", results, "fullFovReconSlice");
if ~isempty(fullFovReconSlice)
    plotFiles.fullFovRecon = mr_compare_save_full_recon_slice(fullFovReconSlice, cfg, ...
        "full_fov_recon", "Full-FOV reconstruction");
end
plotFiles.fullTruncatedRecon = "";
fullTruncatedReconSlice = context_slice_or_result(contextSlices, "truncated", results, "fullTruncatedReconSlice");
if ~isempty(fullTruncatedReconSlice)
    plotFiles.fullTruncatedRecon = mr_compare_save_full_recon_slice(fullTruncatedReconSlice, cfg, ...
        "truncated_full_recon", "Truncated FOV zero-padded");
end
plotFiles.fullMultiresRecon = strings(0, 1);
fullMultiresReconSlices = contextSlices.multires;
if isempty(fieldnames(fullMultiresReconSlices)) && isfield(results, "fullMultiresReconSlices")
    fullMultiresReconSlices = results.fullMultiresReconSlices;
end
if ~isempty(fieldnames(fullMultiresReconSlices))
    names = fieldnames(fullMultiresReconSlices);
    for ii = 1:numel(names)
        name = string(names{ii});
        plotFiles.fullMultiresRecon(end + 1, 1) = mr_compare_save_full_recon_slice( ...
            fullMultiresReconSlices.(names{ii}), cfg, name + "_full_recon", ...
            multires_full_recon_label(name));
    end
end
end

function label = multires_full_recon_label(name)
factorText = replace(extractAfter(name, "multires_"), "p", ".");
label = "MR " + replace(factorText, "em", "e-") + " full FOV";
end

function results = load_results(resultsInput)
if ischar(resultsInput) || isstring(resultsInput)
    loaded = load(resultsInput, "results");
    results = loaded.results;
else
    results = resultsInput;
end
end

function cfg = apply_overrides(cfg, cfgOverrides)
if isempty(cfgOverrides)
    return
end
names = fieldnames(cfgOverrides);
for ii = 1:numel(names)
    cfg.(names{ii}) = cfgOverrides.(names{ii});
end
end

function cfg = apply_plot_defaults(cfg)
if ~isfield(cfg, "sliceClim")
    cfg.sliceClim = [];
end
if ~isfield(cfg, "shareSliceColorScale")
    cfg.shareSliceColorScale = true;
end
cfg.shareSliceColorScale = logical(cfg.shareSliceColorScale);
if ~isfield(cfg, "colormap")
    cfg.colormap = "gray";
end
if ~isfield(cfg, "showPlotTitles")
    cfg.showPlotTitles = false;
end
cfg.showPlotTitles = logical(cfg.showPlotTitles);
if ~isfield(cfg, "useLatexInterpreter")
    cfg.useLatexInterpreter = true;
end
cfg.useLatexInterpreter = logical(cfg.useLatexInterpreter);
end

function [caseVolumes, contextSlices] = get_slice_volumes(results, cfg)
caseVolumes = results.sliceVolumes;
contextSlices = struct("fullFov", [], "truncated", [], "multires", struct());
if ~isfield(results, "config") || ~isfield(results.config, "slicePlotIteration") ...
        || cfg.slicePlotIteration == results.config.slicePlotIteration
    return
end

if ~isfield(results, "iterationVolumeFile") || strlength(string(results.iterationVolumeFile)) == 0 ...
        || ~isfile(results.iterationVolumeFile)
    warning("mr_compare:SliceIterationUnavailable", ...
        "Using saved slice volumes from iteration %d because checkpoint volumes are unavailable for iteration %d.", ...
        results.config.slicePlotIteration, cfg.slicePlotIteration);
    return
end

loaded = load(results.iterationVolumeFile, "iterationVolumes");
iterationVolumes = loaded.iterationVolumes;
try
    caseVolumes = struct();
    if isfield(iterationVolumes, "full_fov")
        caseVolumes.full_fov = mr_compare_get_saved_iteration_volume( ...
            iterationVolumes.full_fov.volumes, iterationVolumes.full_fov.iterations, cfg.slicePlotIteration);
    end
    if isfield(iterationVolumes, "truncated")
        caseVolumes.truncated = mr_compare_get_saved_iteration_volume( ...
            iterationVolumes.truncated.volumes, ...
            iterationVolumes.truncated.iterations, cfg.slicePlotIteration);
    end

    names = fieldnames(iterationVolumes);
    for ii = 1:numel(names)
        name = names{ii};
        if startsWith(name, "multires_") && isfield(iterationVolumes.(name), "volumes")
            caseVolumes.(name) = mr_compare_get_saved_iteration_volume( ...
                iterationVolumes.(name).volumes, iterationVolumes.(name).iterations, cfg.slicePlotIteration);
        end
    end
    if isfield(iterationVolumes, "fullFovSliceImages")
        savedSlices = iterationVolumes.fullFovSliceImages;
        contextSlices.fullFov = get_saved_context_slice(savedSlices, "full_fov", cfg.slicePlotIteration);
        contextSlices.truncated = get_saved_context_slice(savedSlices, "truncated", cfg.slicePlotIteration);
        for ii = 1:numel(names)
            name = names{ii};
            if startsWith(name, "multires_")
                contextSlices.multires.(name) = get_saved_context_slice( ...
                    savedSlices, name, cfg.slicePlotIteration);
            end
        end
    end
catch ME
    warning("mr_compare:SliceIterationUnavailable", ...
        "Using saved slice volumes from iteration %d because iteration %d could not be loaded: %s", ...
        results.config.slicePlotIteration, cfg.slicePlotIteration, ME.message);
    caseVolumes = results.sliceVolumes;
    contextSlices = struct("fullFov", [], "truncated", [], "multires", struct());
end
end

function sliceData = get_saved_context_slice(savedSlices, name, iteration)
sliceData = [];
if ~isfield(savedSlices, name) || ~isfield(savedSlices, "iterations")
    return
end
frameIndex = find(double(savedSlices.iterations) == double(iteration), 1, "first");
if isempty(frameIndex)
    return
end
images = savedSlices.(name);
sliceData = struct( ...
    "image", images(:, :, frameIndex), ...
    "highResolutionRectangle", savedSlices.highResolutionRectangle, ...
    "highResolutionSliceIndex", savedSlices.highResolutionSliceIndex, ...
    "fullFovSliceIndex", savedSlices.fullFovSliceIndex, ...
    "reconstructionIteration", double(iteration));
end

function sliceData = context_slice_or_result(contextSlices, contextName, results, resultName)
sliceData = contextSlices.(contextName);
if isempty(sliceData) && isfield(results, resultName)
    sliceData = results.(resultName);
end
end
