function saveIterations = mr_compare_full_fov_save_iterations(cfg)
%MR_COMPARE_FULL_FOV_SAVE_ITERATIONS Full-FOV save checkpoints.

comparisonIterations = double(cfg.comparisonIterations(:));
saveIterations = [comparisonIterations; double(cfg.reconstructionIterations)];
if mr_compare_has_update_metrics(cfg)
    saveIterations = [saveIterations; comparisonIterations - 1];
end
saveIterations = unique(saveIterations);
saveIterations = saveIterations( ...
    saveIterations >= 1 & saveIterations <= double(cfg.reconstructionIterations));
saveIterations = saveIterations(:)';
end
