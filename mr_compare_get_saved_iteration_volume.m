function volume = mr_compare_get_saved_iteration_volume(pz, savedIterations, iterationNumber)
%MR_COMPARE_GET_SAVED_ITERATION_VOLUME Extract a saveNIter checkpoint volume.
%
% savedIterations are one-based full iteration numbers used by this suite.
% OMEGA receives saveNIter as zero-based values and writes checkpoints in
% that order into the fourth output dimension.

savedIterations = savedIterations(:)';
position = find(savedIterations == iterationNumber, 1, "first");
if isempty(position)
    error("Iteration %d was not requested in saveNIter.", iterationNumber);
end

if iscell(pz)
    volume = mr_compare_get_saved_iteration_volume(pz{1}, savedIterations, iterationNumber);
    return
end

if ndims(pz) < 4
    volume = squeeze(pz);
    return
end

if size(pz, 4) < position
    error("Reconstruction output has %d saved frames, cannot read requested position %d.", size(pz, 4), position);
end

if ndims(pz) >= 5
    volume = squeeze(pz(:, :, :, position, 1));
else
    volume = squeeze(pz(:, :, :, position));
end
end
