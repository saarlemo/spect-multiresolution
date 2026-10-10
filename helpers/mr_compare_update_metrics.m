function rec = mr_compare_update_metrics(previous, estimate, modelName, iteration, factor, metrics)
%MR_COMPARE_UPDATE_METRICS Compute update-size metrics between iterations.

if nargin < 6 || isempty(metrics)
    metrics = ["update_norm" "relative_update_norm"];
end
metrics = string(metrics);

previous = single(previous);
estimate = single(estimate);
if ~isequal(size(previous), size(estimate))
    estimate = imresize3(estimate, size(previous), "Method", "nearest");
end

mask = isfinite(previous) & isfinite(estimate);
prev = double(previous(mask));
est = double(estimate(mask));
update = est - prev;
updateNorm = norm(update(:));
previousNorm = norm(prev(:));
if previousNorm == 0
    previousNorm = eps;
end

rec = struct();
rec.referenceType = "previous_iteration";
rec.model = string(modelName);
rec.iteration = double(iteration);
rec.voxelFactor = double(factor);

for metric = metrics(:)'
    switch lower(string(metric))
        case "update_norm"
            rec.update_norm = updateNorm;
        case "relative_update_norm"
            rec.relative_update_norm = updateNorm / previousNorm;
        case "update_rmse"
            rec.update_rmse = sqrt(mean(update .^ 2));
        case "relative_update_rmse"
            previousRms = sqrt(mean(prev .^ 2));
            rec.relative_update_rmse = sqrt(mean(update .^ 2)) / max(previousRms, eps);
    end
end
end
