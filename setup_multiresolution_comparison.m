function suiteDir = setup_multiresolution_comparison()
%SETUP_MULTIRESOLUTION_COMPARISON Add the suite and OMEGA dependencies.

suiteDir = fileparts(mfilename("fullpath"));
repoRoot = fileparts(suiteDir);

addpath(suiteDir);
addpath(fullfile(suiteDir, "helpers"));
addpath(repoRoot);

sourceDir = fullfile(repoRoot, "source", "m-files");
if isfolder(sourceDir)
    addpath(genpath(sourceDir));
end

% OMEGA's compiled projector MEX files live beside their C++ sources.
% Add this directory explicitly so forwardProjection/backwardProjection can
% resolve the projector built on the current host.
cppDir = fullfile(repoRoot, "source", "cpp");
if isfolder(cppDir)
    addpath(cppDir);
end

openclDir = fullfile(repoRoot, "source", "opencl");
if isfolder(openclDir)
    addpath(openclDir);
end

veritonHelperDir = fullfile(fileparts(repoRoot), "VeritonCT");
if isfolder(veritonHelperDir)
    addpath(veritonHelperDir);
    veritonImplementationDir = fullfile(veritonHelperDir, "veriton");
    if isfolder(veritonImplementationDir)
        addpath(veritonImplementationDir);
    end
    gateImplementationDir = fullfile(veritonHelperDir, "gate");
    if isfolder(gateImplementationDir)
        addpath(gateImplementationDir);
    end
end
end
