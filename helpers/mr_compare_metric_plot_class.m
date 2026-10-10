function className = mr_compare_metric_plot_class(metricName)
%MR_COMPARE_METRIC_PLOT_CLASS Return the reconstruction set used for a metric plot.

excludeTruncatedFovMetrics = "log_likelihood";
if ismember(lower(string(metricName)), excludeTruncatedFovMetrics)
    className = "exclude_truncated_fov";
else
    className = "all_reconstructions";
end
end
