function options = set_osem_only(options)
%SET_OSEM_ONLY Disable common alternative algorithms for a clean OSEM run.

namesFalse = ["MRAMLA" "RAMLA" "ROSEM" "RBI" "DRAMA" "COSEM" "ECOSEM" ...
    "ACOSEM" "OSL_OSEM" "ROSEM_MAP" "BSREM" "MBSREM" "PKMA" "SPS" ...
    "PDHG" "PDHGKL" "PDHGL1" "FISTA" "FISTAL1" "LSQR" "CGLS" ...
    "SART" "ASD_POCS" "SAGA" "BB" "FDK"];
for name = namesFalse
    if isfield(options, name)
        options.(name) = false;
    end
end
options.OSEM = true;
if isfield(options, "OSL_COSEM")
    options.OSL_COSEM = false;
end

options.OSEM = true;
options.ROSEM = false;
options.lambda = 0;

end
