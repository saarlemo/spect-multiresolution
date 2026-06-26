function options = XCAT_veriton_options(varargin)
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

% Data paths: NEMA iQ with water, matching SPECT_main_Veriton.m.
if strlength(string(args.fpath)) > 0
    options.fpath = char(args.fpath);
else
    options.fpath = strcat(path0, '/niilo/Documents/tomodata/GATE/XCAT/xcat_350MBq_v2/projections_csv');
end
if strlength(string(args.fpathCT)) > 0
    options.fpathCT = char(args.fpathCT);
else
    options.fpathCT = strcat(path0, '/niilo/Documents/tomodata/GATE/XCAT/xcat_350MBq_v2/mumap');
end

f = fopen(strcat(options.fpathCT, '/mumap.raw'));
att_data = fread(f, 'float32');
fclose(f);
att_data = reshape(att_data, 128, 128, 128);
att_data = flip(att_data, 2);
att_data = rot90(att_data);
options.vaimennus = att_data;
options.attenuationVoxelSize = 2.46 * [1 1 1];
options = rmfield(options, 'fpathCT');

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
options.Nx = 48; % X-direction
options.Ny = 48; % Y-direction
options.Nz = 48; % Z-direction (number of axial slices)

%%% FOV size [mm]
options.FOVa_x =    1* options.dPitchX*48; % [mm], x-axis of FOV (transaxial)
options.FOVa_y =    1* options.dPitchX*48; % [mm], y-axis of FOV (transaxial)
options.axial_fov = 1* options.dPitchY*48; % [mm], z-axis of FOV (axial)

%%% FOV offset [mm]
options.oOffsetX = 10*options.dPitchX;
options.oOffsetY = -16*options.dPitchX;
options.oOffsetZ = 14*options.dPitchY;

options.flipImageX = false;
options.flipImageY = false;
options.flipImageZ = false;

% Extended FOV metadata. Individual comparison cases will toggle EFOV and
% multiresolution, but the physical definition comes from here.
options.useTotLength = true;
options.useEFOV = true;
options.eFOVSize = [128 * options.dPitchX, 128 * options.dPitchX, 128 * options.dPitchY];
options.eFOVShift = -[options.oOffsetX, options.oOffsetY, options.oOffsetZ];
options.useMultiResolutionVolumes = true;
options.multiResolutionScale = 1 / 4;
options = CTEFOVCorrection(options);
options.storeMultiResolution = true;

% Corrections.
options.attenuation_correction = true;
options.CT_attenuation = false;
options.useMaskBP = false;
options.normalization_correction = false;
options.useMaskFP = false;
options.scatter_correction = false;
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
options.implementation = 2 + 3 * double(ismac);
options.use_device = 0;
options.use_CUDA = ~ismac;
options.use_CPU = false;
options.projector_type = 2;
options.Niter = 1;
options.saveNIter = [];
options.subsets = 32;
options.subset_type = 8;
options.x0 = ones(options.NxOrig, options.NyOrig, options.NzOrig);
options.useMAD = true;
options.useImages = true;

options = set_osem_only(options);
options.enforcePositivity = true;
options.lambda = 0;
options.referenceImage = "";
end
