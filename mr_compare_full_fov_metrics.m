function rec = mr_compare_full_fov_metrics(volume, modelName, iteration, factor, metrics, cfg)
%MR_COMPARE_FULL_FOV_METRICS Compute metrics that need the full FOV.

metrics = string(metrics(:)');
rec = struct();
rec.referenceType = "full_fov_cnr";
rec.model = string(modelName);
rec.iteration = double(iteration);
rec.voxelFactor = double(factor);

for metric = metrics
    switch lower(metric)
        case "cnr"
            rec.cnr = mr_compare_cnr(volume, volume, cfg);
        otherwise
            warning("mr_compare:UnsupportedFullFovMetric", ...
                "Skipping unsupported full-FOV metric '%s'.", metric);
    end
end
end
