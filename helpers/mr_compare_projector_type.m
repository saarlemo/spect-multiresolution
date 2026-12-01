function projectorType = mr_compare_projector_type()
%MR_COMPARE_PROJECTOR_TYPE Read the projector selection for the comparison.

value = strtrim(string(getenv("OMEGA_MULTIRES_PROJECTOR_TYPE")));
if strlength(value) == 0
    projectorType = 2;
elseif ismember(value, ["1", "2"])
    projectorType = str2double(value);
else
    error("mr_compare:InvalidProjector", "OMEGA_MULTIRES_PROJECTOR_TYPE must be 1 or 2.");
end
end
