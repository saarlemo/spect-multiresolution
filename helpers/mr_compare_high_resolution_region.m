function region = mr_compare_high_resolution_region(highParam, fullParam)
%MR_COMPARE_HIGH_RESOLUTION_REGION Locate the high-resolution ROI in full FOV.

fullSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
dummyFullVolume = zeros(fullSize, "single");
[~, region] = mr_compare_crop_high_resolution_region(dummyFullVolume, highParam, fullParam);
end
