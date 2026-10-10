function volume = mr_compare_get_iteration_volume(pz, iterationNumber)
%MR_COMPARE_GET_ITERATION_VOLUME Extract a dense volume at an iteration.

if iscell(pz)
    volume = mr_compare_get_multires_high_resolution_volume(pz, iterationNumber);
    return
end

nd = ndims(pz);
if nd < 4
    volume = squeeze(pz);
    return
end

n4 = size(pz, 4);
if n4 >= iterationNumber + 1
    idx = iterationNumber + 1;
elseif n4 >= iterationNumber
    idx = iterationNumber;
else
    idx = n4;
end

if nd >= 5
    volume = squeeze(pz(:, :, :, idx, 1));
else
    volume = squeeze(pz(:, :, :, idx));
end
end
