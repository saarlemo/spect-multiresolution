function options = mr_compare_disable_maskbp(options)
%MR_COMPARE_DISABLE_MASKBP Ensure a maskBP fetched for metrics is not used.

if isfield(options, "maskBP")
    options = rmfield(options, "maskBP");
end
options.useMaskBP = false;
options.maskBPZ = 1;
end
