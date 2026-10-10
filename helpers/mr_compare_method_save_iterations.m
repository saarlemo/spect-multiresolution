function saveIterations = mr_compare_method_save_iterations(cfg)
%MR_COMPARE_METHOD_SAVE_ITERATIONS Checkpoints for non-ground-truth methods.

comparisonIterations = double(cfg.comparisonIterations(:)');
saveIterations = [comparisonIterations, double(cfg.reconstructionIterations)];
if mr_compare_has_update_metrics(cfg)
    saveIterations = [saveIterations, comparisonIterations - 1];
end
saveIterations = unique(saveIterations);
saveIterations = saveIterations( ...
    saveIterations >= 1 & saveIterations <= double(cfg.reconstructionIterations));
end
