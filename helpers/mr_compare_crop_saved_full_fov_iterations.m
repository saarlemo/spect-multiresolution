function volumes = mr_compare_crop_saved_full_fov_iterations(gtPz, savedIterations, highParam, fullParam)
%MR_COMPARE_CROP_SAVED_FULL_FOV_ITERATIONS Crop full-FOV checkpoints.

savedIterations = savedIterations(:)';
fullVolume = mr_compare_get_saved_iteration_volume(gtPz, savedIterations, savedIterations(1));
firstCrop = mr_compare_crop_high_resolution_region(fullVolume, highParam, fullParam);
volumes = zeros([size(firstCrop), numel(savedIterations)], "like", firstCrop);
volumes(:, :, :, 1) = firstCrop;
for ii = 2:numel(savedIterations)
    fullVolume = mr_compare_get_saved_iteration_volume(gtPz, savedIterations, savedIterations(ii));
    volumes(:, :, :, ii) = mr_compare_crop_high_resolution_region(fullVolume, highParam, fullParam);
end
end
