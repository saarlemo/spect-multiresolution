function value = mr_compare_ms_ssim(reference, estimate)
%MR_COMPARE_MS_SSIM Volumetric multiscale structural similarity.

if exist("multissim3", "file") ~= 2
    error("mr_compare:MSSSIMUnavailable", ...
        "MATLAB's multissim3 function is required for MS-SSIM metrics.");
end

reference = single(reference);
estimate = single(estimate);
if ndims(reference) ~= 3 || ndims(estimate) ~= 3
    error("mr_compare:MSSSIMRequiresVolumes", ...
        "MS-SSIM requires two 3-D volumes.");
end

finiteMask = isfinite(reference) & isfinite(estimate);
if ~any(finiteMask(:))
    value = NaN;
    return
end

rangeValues = [double(reference(finiteMask)); double(estimate(finiteMask))];
dynamicRange = max(rangeValues) - min(rangeValues);
if ~isfinite(dynamicRange) || dynamicRange <= 0
    value = double(isequal(reference, estimate));
    return
end

reference(~isfinite(reference)) = 0;
estimate(~isfinite(estimate)) = 0;
value = multissim3(estimate, reference, "DynamicRange", dynamicRange);
end
