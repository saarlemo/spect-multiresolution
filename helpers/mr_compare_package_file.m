function packageFile = mr_compare_package_file(suiteDir, caseName)
%MR_COMPARE_PACKAGE_FILE Locate a reconstruction package or use raw inputs.

override = "OMEGA_" + caseName + "_MAT_FILE";
packageFile = string(getenv(override));
if strlength(packageFile) > 0
    if ~isfile(packageFile)
        error("mr_compare:MissingPackage", "%s points to a missing file: %s", override, packageFile);
    end
    return
end

fileName = "multiresolution_" + caseName + ".mat";
dataDir = string(getenv("OMEGA_MULTIRES_DATA_DIR"));
if strlength(dataDir) > 0
    packageFile = fullfile(dataDir, fileName);
    if ~isfile(packageFile)
        error("mr_compare:MissingPackage", "Package not found: %s", packageFile);
    end
    return
end

rawInputs = ["OMEGA_" + caseName + "_SPECT_DIR", "OMEGA_" + caseName + "_CT_DIR"];
if caseName == "NEMA"
    rawInputs(end + 1) = "OMEGA_TOMODATA_ROOT";
else
    rawInputs(end + 1) = "OMEGA_XCAT_DATA_DIR";
end
for variable = rawInputs
    if ~isempty(getenv(variable))
        return
    end
end

for folder = [fullfile(fileparts(suiteDir), "data"), string(suiteDir)]
    candidate = fullfile(folder, fileName);
    if isfile(candidate)
        packageFile = candidate;
        return
    end
end
error("mr_compare:MissingPackage", ...
    "Place %s in the sibling data folder or set %s.", fileName, override);
end
