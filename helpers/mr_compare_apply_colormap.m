function mr_compare_apply_colormap(cfg)
%MR_COMPARE_APPLY_COLORMAP Apply configured colormap to the current figure.

if isfield(cfg, "colormap") && ~isempty(cfg.colormap)
    cmap = cfg.colormap;
else
    cmap = "gray";
end

if isnumeric(cmap)
    colormap(cmap);
else
    colormap(char(string(cmap)));
end
end
