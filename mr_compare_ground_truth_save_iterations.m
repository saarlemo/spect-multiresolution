function saveIterations = mr_compare_ground_truth_save_iterations(cfg)
%MR_COMPARE_GROUND_TRUTH_SAVE_ITERATIONS Ground-truth save checkpoints.

comparisonIterations = double(cfg.comparisonIterations(:));
saveIterations = [comparisonIterations; double(cfg.groundTruthIterations)];
if mr_compare_has_update_metrics(cfg)
    saveIterations = [saveIterations; comparisonIterations - 1];
end
saveIterations = unique(saveIterations);
saveIterations = saveIterations(saveIterations >= 1 & saveIterations <= double(cfg.groundTruthIterations));
saveIterations = saveIterations(:)';
end
