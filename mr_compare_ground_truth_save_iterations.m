function saveIterations = mr_compare_ground_truth_save_iterations(cfg)
%MR_COMPARE_GROUND_TRUTH_SAVE_ITERATIONS Ground-truth save checkpoints.

saveIterations = unique([double(cfg.comparisonIterations(:)); double(cfg.groundTruthIterations)]);
saveIterations = saveIterations(saveIterations >= 1 & saveIterations <= double(cfg.groundTruthIterations));
saveIterations = saveIterations(:)';
end
