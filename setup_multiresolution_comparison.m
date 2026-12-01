function suiteDir = setup_multiresolution_comparison()
%SETUP_MULTIRESOLUTION_COMPARISON Add the suite and OMEGA dependencies.

suiteDir = fileparts(mfilename("fullpath"));
repoRoot = fileparts(suiteDir);

addpath(suiteDir);
addpath(fullfile(suiteDir, "helpers"));
addpath(fullfile(suiteDir, "visualization"));
addpath(fullfile(suiteDir, "reconstructions"));
addpath(repoRoot);

omegaRoot = string(getenv("OMEGA_REPO_ROOT"));
if strlength(omegaRoot) == 0
    omegaRoot = string(repoRoot);
    if ~isfolder(fullfile(omegaRoot, "source", "m-files"))
        omegaRoot = fullfile(repoRoot, "OMEGA");
        if ~isfolder(fullfile(omegaRoot, "source", "m-files"))
            omegaRoot = fullfile(repoRoot, "OMEGA_metal");
        end
    end
end
sourceDir = fullfile(omegaRoot, "source", "m-files");
if isfolder(sourceDir)
    addpath(genpath(sourceDir));
end

% OMEGA's compiled projector MEX files live beside their C++ sources.
% Add this directory explicitly so forwardProjection/backwardProjection can
% resolve the projector built on the current host.
cppDir = fullfile(omegaRoot, "source", "cpp");
if isfolder(cppDir)
    addpath(cppDir);
end

openclDir = fullfile(omegaRoot, "source", "opencl");
if isfolder(openclDir)
    addpath(openclDir);
end

veritonHelperDir = string(getenv("VERITON_PROJECT_ROOT"));
if strlength(veritonHelperDir) == 0
    veritonHelperDir = fullfile(repoRoot, "VeritonCT");
end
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
