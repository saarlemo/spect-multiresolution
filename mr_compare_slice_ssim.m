function value = mr_compare_slice_ssim(reference, estimate)
%MR_COMPARE_SLICE_SSIM MATLAB SSIM for reconstruction volumes.

if exist("ssim", "file") ~= 2
    error("mr_compare:SSIMUnavailable", ...
        "MATLAB's ssim function is required for SSIM metrics.");
end

reference = single(reference);
estimate = single(estimate);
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
value = ssim(estimate, reference, "DynamicRange", dynamicRange);
end
