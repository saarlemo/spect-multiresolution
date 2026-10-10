function volume = mr_compare_get_multires_high_resolution_volume(pz, ~)
%MR_COMPARE_GET_MULTIRES_HIGH_RESOLUTION_VOLUME Return stored main volume.

if ~iscell(pz)
    volume = squeeze(pz);
    return
end
volume = squeeze(pz{1});
end
