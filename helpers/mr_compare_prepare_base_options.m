function options = mr_compare_prepare_base_options(options)
%MR_COMPARE_PREPARE_BASE_OPTIONS Normalize fields used by the suite.

required = ["Nx" "Ny" "Nz" "FOVa_x" "FOVa_y" "axial_fov" "SinM"];
for name = required
    if ~isfield(options, name)
        error("Prepared options is missing required field '%s'.", name);
    end
end

if ~isfield(options, "FOVxOrig")
    options.FOVxOrig = scalar_first(options.FOVa_x);
end
if ~isfield(options, "FOVyOrig")
    options.FOVyOrig = scalar_first(options.FOVa_y);
end
if ~isfield(options, "axialFOVOrig")
    options.axialFOVOrig = scalar_first(options.axial_fov);
end
if ~isfield(options, "NxOrig")
    options.NxOrig = scalar_first(options.Nx);
end
if ~isfield(options, "NyOrig")
    options.NyOrig = scalar_first(options.Ny);
end
if ~isfield(options, "NzOrig")
    options.NzOrig = scalar_first(options.Nz);
end
if ~isfield(options, "eFOVShift")
    options.eFOVShift = [0 0 0];
end

if ~isfield(options, "eFOVSize")
    options.eFOVSize = [scalar_first(options.FOVa_x), scalar_first(options.FOVa_y), scalar_first(options.axial_fov)];
end

options.FOVa_x = scalar_first(options.FOVa_x);
options.FOVa_y = scalar_first(options.FOVa_y);
options.axial_fov = scalar_first(options.axial_fov);
options.Nx = uint32(scalar_first(options.Nx));
options.Ny = uint32(scalar_first(options.Ny));
options.Nz = uint32(scalar_first(options.Nz));
end

function value = scalar_first(value)
value = value(1);
end
