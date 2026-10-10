function clim = mr_compare_slice_clim(values, cfg)
%MR_COMPARE_SLICE_CLIM Compute color limits for reconstruction slice plots.

if isfield(cfg, "sliceClim") && ~isempty(cfg.sliceClim)
    clim = double(cfg.sliceClim);
    return
end

values = double(values(:));
values = values(isfinite(values));
if isempty(values)
    clim = [0 1];
    return
end

clim = prctile(values, [1 99.5]);
if clim(1) == clim(2)
    clim = [min(values) max(values)];
end
if clim(1) == clim(2)
    clim = clim(1) + [-0.5 0.5];
end
end
