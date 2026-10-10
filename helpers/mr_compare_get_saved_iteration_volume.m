function volume = mr_compare_get_saved_iteration_volume(pz, savedIterations, iterationNumber)
%MR_COMPARE_GET_SAVED_ITERATION_VOLUME Extract a saveNIter checkpoint volume.
%
% savedIterations are one-based full iteration numbers used by this suite.
% OMEGA receives saveNIter as zero-based values. Implementation 2 returns
% volumes as [Nx,Ny,Nz,Nt,saves]; older/other outputs may use
% [Nx,Ny,Nz,saves,Nt] or [Nx,Ny,Nz,saves].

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

if size(pz, 5) == numel(savedIterations)
    % Current implementation-2 layout: timestep is dimension 4 and saved
    % iteration is dimension 5. The comparison uses one timestep.
    volume = squeeze(pz(:, :, :, 1, position));
elseif size(pz, 4) >= position
    % Legacy/static layout with saved iterations in dimension 4.
    if ndims(pz) >= 5
        volume = squeeze(pz(:, :, :, position, 1));
    else
        volume = squeeze(pz(:, :, :, position));
    end
else
    error("Reconstruction output has %d frames in dimension 4 and %d in dimension 5; cannot read saved iteration %d at position %d.", ...
        size(pz, 4), size(pz, 5), iterationNumber, position);
end
end
