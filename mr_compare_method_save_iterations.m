function saveIterations = mr_compare_method_save_iterations(cfg)
%MR_COMPARE_METHOD_SAVE_ITERATIONS Checkpoints for non-ground-truth methods.

saveIterations = [double(cfg.comparisonIterations(:)'), double(cfg.groundTruthIterations)];
saveIterations = unique(saveIterations);
saveIterations = saveIterations(saveIterations >= 1 & saveIterations <= double(cfg.groundTruthIterations));
end
