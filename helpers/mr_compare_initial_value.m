function x0 = mr_compare_initial_value(options, baseOptions, mode)
%MR_COMPARE_INITIAL_VALUE Create a compatible initial image.

if isfield(baseOptions, "x0") && isnumeric(baseOptions.x0) && all(baseOptions.x0(:) == baseOptions.x0(1))
    value = single(baseOptions.x0(1));
else
    value = single(1);
end

switch string(mode)
    case "full"
        x0 = ones(double(options.Nx), double(options.Ny), double(options.Nz), "single") * value;
    otherwise
        x0 = ones(double(baseOptions.NxOrig), double(baseOptions.NyOrig), double(baseOptions.NzOrig), "single") * value;
end
end
