function options = NEMA_veriton_options(varargin)
%MR_COMPARE_VERITON_OPTIONS Prepared Veriton-CT SPECT options for the suite.
%
% This is a suite-local copy of the relevant SPECT_main_Veriton.m settings.
% It returns options after CTEFOVCorrection and loadVeritonData, but before
% any reconstruction is started.
%
% Optional name-value overrides:
%   "fpath"       SPECT data path
%   "fpathCT"     CT attenuation path
%   "loadData"    true/false, default true

inputs = inputParser;
inputs.addParameter("fpath", "", @(x) ischar(x) || isstring(x));
inputs.addParameter("fpathCT", "", @(x) ischar(x) || isstring(x));
inputs.addParameter("loadData", true, @(x) islogical(x) || isnumeric(x));
inputs.parse(varargin{:});
args = inputs.Results;

suiteDir = fileparts(mfilename("fullpath"));
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
addpath(genpath(fullfile(repoRoot, "source", "m-files")));
localVeritonHelperDir = fullfile(repoRoot, "VeritonCT", "codex-output");
externalVeritonHelperDir = fullfile(fileparts(repoRoot), "VeritonCT", "codex-output");
if exist(localVeritonHelperDir, "dir")
    addpath(genpath(localVeritonHelperDir));
end
if exist(externalVeritonHelperDir, "dir")
    addpath(genpath(externalVeritonHelperDir));
end

if ismac
    path0 = "/Users";
else
    path0 = "/home";
end

options = struct();

% Data paths: 2025-01-10 NEMA iQ acquisition with known activity.
if strlength(string(args.fpath)) > 0
    options.fpath = char(args.fpath);
else
    options.fpath = char(strcat(path0, ...
        '/niilo/Documents/tomodata/Veriton/250110_IQ_phantom_withWater/Patient_20250110/Study_1/Scan_7/Bed_1'));
end
if strlength(string(args.fpathCT)) > 0
    options.fpathCT = char(args.fpathCT);
else
    options.fpathCT = char(strcat(path0, ...
        '/niilo/Documents/tomodata/Veriton/250110_IQ_phantom_withWater/Patient_20250110/Study_1/Scan_4/Bed_1/Report_1'));
end

% Scanner properties.
options.SPECT = true;
options.machine_name = "Veriton-CT";
options.nHeads = 12;
options.CORtoDetectorSurface = 10.56;
options.cr_p = 9.525;
options.dPitchX = 2.46;
options.dPitchY = 2.46;
options.nRowsD = 16;
options.nColsD = 128;

% Original high-resolution image region.
options.Nx = 32; % X-direction
options.Ny = 32; % Y-direction
options.Nz = 24; % Z-direction (number of axial slices)

%%% FOV size [mm]
options.FOVa_x =    32* options.dPitchX; % [mm], x-axis of FOV (transaxial)
options.FOVa_y =    32* options.dPitchX; % [mm], y-axis of FOV (transaxial)
options.axial_fov = 24* options.dPitchY; % [mm], z-axis of FOV (axial)

%%% FOV offset [mm]
options.oOffsetX = -20*options.dPitchX;%-10*options.dPitchX;
options.oOffsetY = -10*options.dPitchX;
options.oOffsetZ = 7*options.dPitchY;

options.flipImageX = false;
options.flipImageY = false;
options.flipImageZ = false;

% Extended FOV metadata. Individual comparison cases will toggle EFOV and
% multiresolution, but the physical definition comes from here.
options.useTotLength = true;
options.useEFOV = true;
options.eFOVSize = [256 * options.dPitchX, 256 * options.dPitchX, 256 * options.dPitchY];
options.eFOVShift = -[options.oOffsetX, options.oOffsetY, options.oOffsetZ];
options.useMultiResolutionVolumes = true;
options.multiResolutionScale = 1 / 4;
options = CTEFOVCorrection(options);
options.storeMultiResolution = true;

% Corrections.
options.attenuation_correction = true;
options.CT_attenuation = false;
options.useMaskBP = true;
options.normalization_correction = true;
options.useMaskFP = true;
options.scatter_correction = true;
options.eWin = [130 151];
options.eWinL = [111 130];
options.eWinU = [151 168];
options.corrections_during_reconstruction = true;

% Orthogonal distance SPECT collimator model.
options.colL = 14.05;
options.colR = 1.03 / 2;
options.colD = 0.1;
options.iR = 3.8;
options.colFxy = inf;
options.colFz = inf;
options.nRays = 1;

% Dynamic/data settings.
options.partitions = 1;
if logical(args.loadData)
    options = loadVeritonData(options);
end
options.beta_temporal = 0.8;
options.temporal_smoothness = false;
options.temporalTV = false;
options.temporalTVsmoothing = 1e-6;
options.use_64bit_atomics = false;

% Reconstruction settings copied from the working example.
options.name = "veriton_ct_multires_comparison";
options.verbose = 1;
options.implementation = 2;
options.use_device = 0;
options.use_CUDA = ~ismac;
options.use_CPU = false;
options.projector_type = 2;
options.Niter = 1;
options.saveNIter = [];
options.subsets = 12;
options.subset_type = 9;
options.x0 = ones(options.NxOrig, options.NyOrig, options.NzOrig);
options.useMAD = true;
options.useImages = true;

options.OSEM = true;
options.enforcePositivity = true;
options.lambda = 0;
options.referenceImage = "";
end
