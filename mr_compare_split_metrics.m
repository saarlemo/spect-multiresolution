function [referenceMetrics, updateMetrics, projectionMetrics] = mr_compare_split_metrics(metrics)
%MR_COMPARE_SPLIT_METRICS Separate metrics by required comparison space.

metrics = string(metrics(:)');
updateMetricNames = ["update_norm" "relative_update_norm" "update_rmse" "relative_update_rmse"];
projectionMetricNames = "log_likelihood";
isUpdateMetric = ismember(lower(metrics), updateMetricNames);
isProjectionMetric = ismember(lower(metrics), projectionMetricNames);
referenceMetrics = metrics(~isUpdateMetric & ~isProjectionMetric);
updateMetrics = metrics(isUpdateMetric);
projectionMetrics = metrics(isProjectionMetric);
end
