function rec = mr_compare_metrics(reference, estimate, modelName, iteration, factor, metrics, referenceType, cfg)
%MR_COMPARE_METRICS Compute scalar image quality metrics.

if nargin < 7 || isempty(referenceType)
    referenceType = "reference";
end
if nargin < 8 || isempty(cfg)
    cfg = struct();
end
metrics = string(metrics);

reference = single(reference);
estimate = single(estimate);
if ~isequal(size(reference), size(estimate))
    estimate = imresize3(estimate, size(reference), "Method", "nearest");
end

mask = isfinite(reference) & isfinite(estimate);
ref = double(reference(mask));
est = double(estimate(mask));
diffVal = est - ref;
rangeVal = max(ref) - min(ref);
if rangeVal == 0
    rangeVal = max(abs(ref));
end
if rangeVal == 0
    rangeVal = 1;
end

rec = struct();
rec.referenceType = string(referenceType);
rec.model = string(modelName);
rec.iteration = double(iteration);
rec.voxelFactor = double(factor);

for metric = metrics(:)'
    switch lower(string(metric))
        case "rmse"
            rec.rmse = sqrt(mean(diffVal .^ 2));
        case "nrmse"
            rec.nrmse = sqrt(mean(diffVal .^ 2)) / rangeVal;
        case "mae"
            rec.mae = mean(abs(diffVal));
        case "psnr"
            mse = mean(diffVal .^ 2);
            rec.psnr = 20 * log10(rangeVal / sqrt(max(mse, eps)));
        case "corr"
            if std(ref) == 0 || std(est) == 0
                rec.corr = NaN;
            else
                c = corrcoef(ref, est);
                rec.corr = c(1, 2);
            end
        case {"ms_ssim", "ssim"}
            rec.ms_ssim = mr_compare_ms_ssim(reference, estimate);
        case "cnr"
            rec.cnr = mr_compare_cnr(reference, estimate, cfg);
        case "signal_cv"
            rec.signal_cv = mr_compare_signal_cv(reference, estimate, cfg);
    end
end
end
