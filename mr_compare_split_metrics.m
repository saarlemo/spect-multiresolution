function [referenceMetrics, updateMetrics] = mr_compare_split_metrics(metrics)
%MR_COMPARE_SPLIT_METRICS Separate reference metrics from update metrics.

metrics = string(metrics(:)');
updateMetricNames = ["update_norm" "relative_update_norm" "update_rmse" "relative_update_rmse"];
isUpdateMetric = ismember(lower(metrics), updateMetricNames);
referenceMetrics = metrics(~isUpdateMetric);
updateMetrics = metrics(isUpdateMetric);
end
