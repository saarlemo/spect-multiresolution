function options = mr_compare_load_options(cfg)
%MR_COMPARE_LOAD_OPTIONS Build the prepared OMEGA options struct.

cacheFile = "";
if isfield(cfg, "usePreparedOptionsCache") && cfg.usePreparedOptionsCache
    if isfield(cfg, "preparedOptionsCacheFile") && strlength(string(cfg.preparedOptionsCacheFile)) > 0
        cacheFile = string(cfg.preparedOptionsCacheFile);
    else
        cacheFile = fullfile(cfg.outputDir, cfg.experimentName + "_prepared_options.mat");
    end
    if isfile(cacheFile)
        loaded = load(cacheFile, "options");
        options = loaded.options;
        return
    end
end

if isfield(cfg, "optionsFactory") && ~isempty(cfg.optionsFactory)
    options = cfg.optionsFactory();
    if strlength(cacheFile) > 0
        save(cacheFile, "options", "-v7.3");
    end
    return
end

error("No options factory found. Set cfg.optionsFactory to a function that returns an OMEGA options struct.");
end
