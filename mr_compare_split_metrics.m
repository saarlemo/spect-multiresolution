function [referenceMetrics, updateMetrics, fullFovMetrics] = mr_compare_split_metrics(metrics)
%MR_COMPARE_SPLIT_METRICS Separate metrics by required comparison space.

metrics = string(metrics(:)');
updateMetricNames = ["update_norm" "relative_update_norm" "update_rmse" "relative_update_rmse"];
fullFovMetricNames = "cnr";
isUpdateMetric = ismember(lower(metrics), updateMetricNames);
isFullFovMetric = ismember(lower(metrics), fullFovMetricNames);
referenceMetrics = metrics(~isUpdateMetric & ~isFullFovMetric);
updateMetrics = metrics(isUpdateMetric);
fullFovMetrics = metrics(isFullFovMetric);
end
