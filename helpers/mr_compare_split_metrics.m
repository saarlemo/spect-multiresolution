function [referenceMetrics, updateMetrics, projectionMetrics, sliceMetrics] = mr_compare_split_metrics(metrics)
%MR_COMPARE_SPLIT_METRICS Separate metrics by required comparison space.

metrics = string(metrics(:)');
updateMetricNames = ["update_norm" "relative_update_norm" "update_rmse" "relative_update_rmse"];
projectionMetricNames = "log_likelihood";
sliceMetricNames = "slice_ms_ssim";
isUpdateMetric = ismember(lower(metrics), updateMetricNames);
isProjectionMetric = ismember(lower(metrics), projectionMetricNames);
isSliceMetric = ismember(lower(metrics), sliceMetricNames);
referenceMetrics = metrics(~isUpdateMetric & ~isProjectionMetric & ~isSliceMetric);
updateMetrics = metrics(isUpdateMetric);
projectionMetrics = metrics(isProjectionMetric);
sliceMetrics = metrics(isSliceMetric);
end
