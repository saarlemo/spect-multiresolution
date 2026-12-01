function options = mr_compare_apply_package(options, packageFile)
%MR_COMPARE_APPLY_PACKAGE Add native OMEGA inputs from a MATLAB package.

data = load(packageFile, "options");
if ~isfield(data, "options") || ~isstruct(data.options) || ~isscalar(data.options)
    error("mr_compare:InvalidPackage", "%s must contain a scalar options struct.", packageFile);
end
required = ["SinM", "ScatterC", "angles", "radiusPerProj", "swivelAngles", ...
    "DetectorVector", "vaimennus", "maskBP"];
usesCustomPsf = ismember(options.projector_type, [2 12 21 22]);
if usesCustomPsf
    required = [required, "gFilter", "gFilterSpacing"];
end
for field = required
    if ~isfield(data.options, field) || isempty(data.options.(field))
        error("mr_compare:InvalidPackage", "%s is missing options.%s.", packageFile, field);
    end
end
fields = string(fieldnames(data.options)).';
if ~usesCustomPsf
    fields = setdiff(fields, ["gFilter", "gFilterSpacing"], "stable");
end
for field = fields
    options.(field) = data.options.(field);
end
end
