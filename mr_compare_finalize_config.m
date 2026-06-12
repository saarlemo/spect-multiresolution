function cfg = mr_compare_finalize_config(cfg)
%MR_COMPARE_FINALIZE_CONFIG Normalize comparison-suite configuration.

cfg.comparisonIterations = unique(double(cfg.comparisonIterations(:)'));
cfg.comparisonIterations = cfg.comparisonIterations(cfg.comparisonIterations >= 1);
if isempty(cfg.comparisonIterations)
    error("cfg.comparisonIterations must contain at least one positive iteration.");
end

cfg.groundTruthIterations = double(cfg.groundTruthIterations);
if cfg.groundTruthIterations < 1
    error("cfg.groundTruthIterations must be positive.");
end

if ~isfield(cfg, "includeFullFovConvergence")
    cfg.includeFullFovConvergence = true;
end
if ~isfield(cfg, "compareToOwnConvergedReference")
    cfg.compareToOwnConvergedReference = true;
end
if ~isfield(cfg, "saveHighResolutionIterationVolumes")
    cfg.saveHighResolutionIterationVolumes = true;
end
if ~isfield(cfg, "highResolutionIterationVolumeFile")
    cfg.highResolutionIterationVolumeFile = "";
end
if ~isfield(cfg, "logIterationTiming")
    cfg.logIterationTiming = true;
end
cfg.logIterationTiming = logical(cfg.logIterationTiming) && logical(cfg.compareToOwnConvergedReference);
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
