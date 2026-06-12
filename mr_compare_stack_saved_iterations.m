function volumes = mr_compare_stack_saved_iterations(pz, savedIterations)
%MR_COMPARE_STACK_SAVED_ITERATIONS Stack saved checkpoint volumes in 4D.

savedIterations = savedIterations(:)';
firstVolume = mr_compare_get_saved_iteration_volume(pz, savedIterations, savedIterations(1));
volumes = zeros([size(firstVolume), numel(savedIterations)], "like", firstVolume);
volumes(:, :, :, 1) = firstVolume;
for ii = 2:numel(savedIterations)
    volumes(:, :, :, ii) = mr_compare_get_saved_iteration_volume(pz, savedIterations, savedIterations(ii));
end
end
