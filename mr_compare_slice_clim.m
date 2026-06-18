function clim = mr_compare_slice_clim(~, cfg)
%MR_COMPARE_SLICE_CLIM Return explicit limits or MATLAB automatic scaling.

if isfield(cfg, "sliceClim") && ~isempty(cfg.sliceClim)
    clim = double(cfg.sliceClim);
    return
end
clim = [];
end
