function tf = mr_compare_has_update_metrics(cfg)
%MR_COMPARE_HAS_UPDATE_METRICS True when cfg.metrics requests update metrics.

if ~isfield(cfg, "metrics")
    tf = false;
    return
end

[~, updateMetrics] = mr_compare_split_metrics(cfg.metrics);
tf = ~isempty(updateMetrics);
end
