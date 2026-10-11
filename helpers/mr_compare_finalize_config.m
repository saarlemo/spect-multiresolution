function cfg = mr_compare_finalize_config(cfg)
%MR_COMPARE_FINALIZE_CONFIG Normalize comparison-suite configuration.

if ~isfield(cfg, "comparisonIterations")
    cfg.comparisonIterations = [];
end
cfg.comparisonIterations = unique(double(cfg.comparisonIterations(:)'));
cfg.comparisonIterations = cfg.comparisonIterations(cfg.comparisonIterations >= 1);
if isempty(cfg.comparisonIterations)
    error("cfg.comparisonIterations must contain at least one positive iteration.");
end

if ~isfield(cfg, "reconstructionIterations") || isempty(cfg.reconstructionIterations)
    cfg.reconstructionIterations = 80;
end
cfg.reconstructionIterations = double(cfg.reconstructionIterations);
if ~isscalar(cfg.reconstructionIterations) ...
        || ~isfinite(cfg.reconstructionIterations) ...
        || cfg.reconstructionIterations < 1
    error("cfg.reconstructionIterations must be positive.");
end
cfg.reconstructionIterations = round(cfg.reconstructionIterations);
if any(cfg.comparisonIterations > cfg.reconstructionIterations)
    warning("mr_compare:ComparisonIterationsClamped", ...
        "Ignoring cfg.comparisonIterations above cfg.reconstructionIterations (%d).", ...
        cfg.reconstructionIterations);
    cfg.comparisonIterations = cfg.comparisonIterations( ...
        cfg.comparisonIterations <= cfg.reconstructionIterations);
end
if isempty(cfg.comparisonIterations)
    cfg.comparisonIterations = cfg.reconstructionIterations;
end

if ~isfield(cfg, "slicePlotIteration")
    cfg.slicePlotIteration = [];
end
if isempty(cfg.slicePlotIteration)
    validSliceIterations = cfg.comparisonIterations( ...
        cfg.comparisonIterations <= cfg.reconstructionIterations);
    if isempty(validSliceIterations)
        cfg.slicePlotIteration = cfg.reconstructionIterations;
    else
        cfg.slicePlotIteration = max(validSliceIterations);
    end
else
    cfg.slicePlotIteration = double(cfg.slicePlotIteration);
end
if ~isscalar(cfg.slicePlotIteration) || cfg.slicePlotIteration < 1
    error("cfg.slicePlotIteration must be empty or a positive scalar iteration number.");
end
cfg.slicePlotIteration = round(cfg.slicePlotIteration);
if cfg.slicePlotIteration > cfg.reconstructionIterations
    warning("mr_compare:SlicePlotIterationClamped", ...
        "cfg.slicePlotIteration (%d) exceeds cfg.reconstructionIterations (%d); using cfg.reconstructionIterations for slice plots.", ...
        cfg.slicePlotIteration, cfg.reconstructionIterations);
    cfg.slicePlotIteration = cfg.reconstructionIterations;
end
cfg.comparisonIterations = unique([cfg.comparisonIterations cfg.slicePlotIteration]);

if ~isfield(cfg, "groundTruthFile")
    cfg.groundTruthFile = "";
end
if ~isfield(cfg, "groundTruthVariable")
    cfg.groundTruthVariable = "";
end
if ~isfield(cfg, "groundTruthInterpolation")
    cfg.groundTruthInterpolation = "linear";
end
cfg.groundTruthInterpolation = validatestring( ...
    char(cfg.groundTruthInterpolation), ["linear" "nearest" "cubic" "makima" "spline"]);
if ~isfield(cfg, "groundTruthFillValue")
    cfg.groundTruthFillValue = 0;
end
if ~isscalar(cfg.groundTruthFillValue) || ~isfinite(double(cfg.groundTruthFillValue))
    error("cfg.groundTruthFillValue must be a finite scalar.");
end
cfg.groundTruthFillValue = single(cfg.groundTruthFillValue);
if ~isfield(cfg, "saveAttenuationMap")
    cfg.saveAttenuationMap = false;
end
cfg.saveAttenuationMap = logical(cfg.saveAttenuationMap);
if ~isfield(cfg, "attenuationMapFile")
    cfg.attenuationMapFile = "";
end
if ~isfield(cfg, "stopAfterSavingAttenuationMap")
    cfg.stopAfterSavingAttenuationMap = false;
end
cfg.stopAfterSavingAttenuationMap = logical(cfg.stopAfterSavingAttenuationMap);
if ~isfield(cfg, "metrics")
    cfg.metrics = [];
end
cfg.metrics = string(cfg.metrics);
cfg.metrics(lower(cfg.metrics) == "ssim") = "ms_ssim";
if ~isfield(cfg, "multiResolutionOnly")
    cfg.multiResolutionOnly = false;
end
if ~isscalar(cfg.multiResolutionOnly)
    error("cfg.multiResolutionOnly must be a scalar logical value.");
end
cfg.multiResolutionOnly = logical(cfg.multiResolutionOnly);
if cfg.multiResolutionOnly && (~isfield(cfg, "multiResolutionVoxelFactors") || ...
        isempty(cfg.multiResolutionVoxelFactors))
    error("cfg.multiResolutionVoxelFactors must contain at least one factor when cfg.multiResolutionOnly=true.");
end
if ~isfield(cfg, "sliceMetricDimension")
    cfg.sliceMetricDimension = 3;
end
cfg.sliceMetricDimension = double(cfg.sliceMetricDimension);
if ~isscalar(cfg.sliceMetricDimension) ...
        || ~ismember(cfg.sliceMetricDimension, 1:3)
    error("cfg.sliceMetricDimension must be 1, 2, or 3.");
end
if ~isfield(cfg, "sliceClim")
    cfg.sliceClim = [];
end
if ~isfield(cfg, "shareSliceColorScale")
    cfg.shareSliceColorScale = true;
end
cfg.shareSliceColorScale = logical(cfg.shareSliceColorScale);
if ~isfield(cfg, "sliceFigureSize")
    cfg.sliceFigureSize = [1000 1000];
end
cfg.sliceFigureSize = double(cfg.sliceFigureSize);
if isscalar(cfg.sliceFigureSize)
    cfg.sliceFigureSize = [cfg.sliceFigureSize cfg.sliceFigureSize];
end
if numel(cfg.sliceFigureSize) ~= 2 || any(~isfinite(cfg.sliceFigureSize)) || any(cfg.sliceFigureSize <= 0)
    error("cfg.sliceFigureSize must be a positive scalar or [width height] in pixels.");
end
cfg.sliceFigureSize = reshape(cfg.sliceFigureSize, 1, 2);
if ~isfield(cfg, "metricTimingFigureSize")
    cfg.metricTimingFigureSize = [600 400];
end
cfg.metricTimingFigureSize = double(cfg.metricTimingFigureSize);
if isscalar(cfg.metricTimingFigureSize)
    cfg.metricTimingFigureSize = [cfg.metricTimingFigureSize cfg.metricTimingFigureSize];
end
if numel(cfg.metricTimingFigureSize) ~= 2 || any(~isfinite(cfg.metricTimingFigureSize)) || any(cfg.metricTimingFigureSize <= 0)
    error("cfg.metricTimingFigureSize must be a positive scalar or [width height].");
end
cfg.metricTimingFigureSize = reshape(cfg.metricTimingFigureSize, 1, 2);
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
if ~isfield(cfg, "cnrMaskVariable")
    cfg.cnrMaskVariable = "";
end
cfg.cnrMaskVariable = string(cfg.cnrMaskVariable);
if ~isfield(cfg, "highResolutionIterationVolumeFile")
    cfg.highResolutionIterationVolumeFile = "";
end
if ~isfield(cfg, "logIterationTiming")
    cfg.logIterationTiming = true;
end
cfg.logIterationTiming = logical(cfg.logIterationTiming);
if ~isfield(cfg, "timingLogVerbose")
    cfg.timingLogVerbose = 2;
end
cfg.timingLogVerbose = max(2, double(cfg.timingLogVerbose));
if ~isfield(cfg, "saveRawTimingLogs")
    cfg.saveRawTimingLogs = true;
end
if ~isfield(cfg, "timingLogDir")
    cfg.timingLogDir = "";
end
if ~isfield(cfg, "iterationTimingFile")
    cfg.iterationTimingFile = "";
end
if ~isfield(cfg, "reconstructionTimingFile")
    cfg.reconstructionTimingFile = "";
end
if ~isfield(cfg, "plotIterationTiming")
    cfg.plotIterationTiming = true;
end
if ~isfield(cfg, "iterationTimingPlotFile")
    cfg.iterationTimingPlotFile = "";
end
end
