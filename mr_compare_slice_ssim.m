function value = mr_compare_slice_ssim(reference, estimate)
%MR_COMPARE_SLICE_SSIM Mean axial SSIM, with NaN fallback if unavailable.

if exist("ssim", "file") ~= 2
    value = NaN;
    return
end

nz = size(reference, 3);
values = NaN(nz, 1);
for zz = 1:nz
    ref = reference(:, :, zz);
    est = estimate(:, :, zz);
    if all(ref(:) == ref(1)) && all(est(:) == est(1))
        continue
    end
    try
        values(zz) = ssim(est, ref);
    catch
        values(zz) = NaN;
    end
end
value = mean(values, "omitnan");
end
