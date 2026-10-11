function options = mr_compare_veriton_options_for_case(caseName, varargin)
%MR_COMPARE_VERITON_OPTIONS_FOR_CASE Shared NEMA/XCAT Veriton setup.

caseName = string(validatestring(char(string(caseName)), {'NEMA', 'XCAT'}));
inputs = inputParser;
inputs.addParameter("fpath", "", @(x) ischar(x) || isstring(x));
inputs.addParameter("fpathCT", "", @(x) ischar(x) || isstring(x));
inputs.addParameter("loadData", true, @(x) islogical(x) || isnumeric(x));
inputs.parse(varargin{:});
args = inputs.Results;
loadData = logical(args.loadData);

options = struct();
options.fpath = configured_path(args.fpath, caseName, "spect");
options.fpathCT = configured_path(args.fpathCT, caseName, "ct");

if loadData
    for pathField = ["fpath", "fpathCT"]
        pathValue = string(options.(char(pathField)));
        if strlength(pathValue) == 0 || ~isfolder(pathValue)
            error("mr_compare:MissingInputPath", ...
                "%s data path for %s is missing or not a directory: %s. Set the matching OMEGA_%s_*_DIR environment variable or pass the path explicitly.", ...
                char(pathField), char(caseName), char(pathValue), char(upper(caseName)));
        end
    end
end

options.SPECT = true;
options.machine_name = "Veriton-CT";
options.nHeads = 12;
options.CORtoDetectorSurface = 10.56;
options.cr_p = 9.525;
options.dPitchX = 2.46;
options.dPitchY = 2.46;
options.nRowsD = 16;
options.nColsD = 128;

if caseName == "NEMA"
    options.Nx = 32;
    options.Ny = 32;
    options.Nz = 24;
    % Place the high-resolution ROI 8 detector pitches lower and 2 pitches
    % farther right than the previous NEMA placement. The eFOV lattice is
    % phased independently below so each ROI boundary falls on an 8-pitch
    % cell boundary (the coarsest multiresolution scale in the suite).
    options.oOffsetX = -12 * options.dPitchX;
    options.oOffsetY = -8 * options.dPitchY;
    options.oOffsetZ = 7 * options.dPitchY;
    options.normalization_correction = true;
    options.useMaskFP = true;
else
    options.Nx = 48;
    options.Ny = 48;
    options.Nz = 48;
    % Place the XCAT high-resolution ROI down and right by eight detector
    % pitches in the transverse plane. Keep its axial source region fixed.
    options.oOffsetX = -8 * options.dPitchX;
    options.oOffsetY = 8 * options.dPitchY;
    options.oOffsetZ = 14 * options.dPitchY;
    options.normalization_correction = false;
    options.useMaskFP = false;
end

options.FOVa_x = options.Nx * options.dPitchX;
options.FOVa_y = options.Ny * options.dPitchX;
options.axial_fov = options.Nz * options.dPitchY;
options.flipImageX = false;
options.flipImageY = false;
options.flipImageZ = false;

options.useTotLength = true;
% Use the SPECT emission-probability super ellipse with total-length
% normalization. NEMA gets its measured geometry from the Veriton loader;
% XCAT's measured geometry is applied below from the simulation inputs on LUMI.
options.useEFOV = true;
options.eFOVSize = [256 * options.dPitchX, 256 * options.dPitchX, 256 * options.dPitchY];
if caseName == "NEMA"
    % Keep the ROI at its requested physical location while phasing the
    % extended grid so the ROI lower boundary is offset by [12, 13, 15]
    % coarse cells from the extended-grid lower boundary. With a 256-pitch
    % extended FOV and ROI dimensions
    % [32, 32, 24] pitches, this makes every multi-resolution slab boundary
    % land on the 8-pitch lattice, avoiding assembly shifts at 2x/4x/8x.
    options.eFOVShift = [16 * options.dPitchX, ...
        8 * options.dPitchY, -4 * options.dPitchY];
else
    % The XCAT ROI is 48 voxels wide in each direction and the extended grid
    % is 256 voxels wide. Its 104-voxel half-margin is divisible by 8, so
    % phase each extended-grid slab boundary on the 8-voxel lattice. The
    % axial ROI location remains fixed while the extended grid is shifted by
    % 16 pitches to align its slab boundary.
    options.eFOVShift = [8 * options.dPitchX, ...
        -8 * options.dPitchY, -16 * options.dPitchY];
end
options.useMultiResolutionVolumes = true;
options.multiResolutionScale = 1 / 4;
options = CTEFOVCorrection(options);
options.storeMultiResolution = true;

if caseName == "XCAT"
    % Set the known scanner ellipse before loadVeritonData builds maskBP.
    % CTEFOVCorrection has already expanded axial_fov to the 256-grid here,
    % so the z radius matches the grid on which the loader samples the mask.
    options.ellipseCenterX = -25.23;
    options.ellipseCenterY = 0.78;
    options.ellipseCenterZ = 0;
    options.ellipseRadiusX = 158.90;
    options.ellipseRadiusY = 221.62;
    options.ellipseRadiusZ = options.axial_fov / 2;
    options.ellipsePower = 2;
    options.ellipseParametersDerived = false;
    options.ellipseCenterOffsetApplied = true;
end

options.attenuation_correction = true;
options.CT_attenuation = true;
% Limit NEMA multiresolution backprojection updates to the scanner's
% super-ellipse. The loader builds maskBP from the Veriton geometry.
if caseName == "NEMA"
    options.useMaskBP = true;
    options.maskBPType = "ellipse";
else
    options.useMaskBP = true;
    options.maskBPType = "ellipse";
end
options.scatter_correction = true;
if caseName == "XCAT"
    % Match the peak and lower scatter channels saved by xcat_210MBq_v8.
    % That simulation does not save an upper scatter channel.
    options.eWin = [129.5924987793 150.60751342773];
    options.eWinL = [108.57749938965 129.5924987793];
    options.eWinU = [];
else
    options.eWin = [130 151];
    options.eWinL = [111 130];
    options.eWinU = [151 168];
end
options.corrections_during_reconstruction = true;

options.colL = 14.05;
options.colR = 1.03 / 2;
options.colD = 0.1;
options.iR = 3.8;
options.colFxy = inf;
options.colFz = inf;
options.nRays = 1;
options.projector_type = 2;

options.partitions = 1;
if loadData
    options = loadVeritonData(options);
    if caseName == "NEMA"
        expectedMaskSize = [double(options.Nx(1)), double(options.Ny(1)), ...
            double(options.Nz(1))];
        if ~isfield(options, "useMaskBP") || ~options.useMaskBP || ...
                ~isfield(options, "maskBP") || isempty(options.maskBP) || ...
                ~isequal(size(options.maskBP), expectedMaskSize)
            error("mr_compare:VeritonEllipseMaskUnavailable", ...
                ["The NEMA suite requires a full-grid ellipse backprojection mask " ...
                 "from the VeritonCT loader; expected mask size [%s]."], ...
                num2str(expectedMaskSize));
        end
    end
    if ~options.attenuation_correction || ~options.CT_attenuation || ...
            ~isfield(options, "veritonAttenuationDomain") || ...
            string(options.veritonAttenuationDomain) ~= "image"
        error("mr_compare:ImageAttenuationUnavailable", ...
            ["The Veriton loader did not retain image-domain attenuation for %s. " ...
             "Check that the CT or MetaImage attenuation input is readable."], caseName);
    end
    if caseName == "NEMA" && options.normalization_correction
        expectedNormalizationSize = [options.nRowsD, options.nColsD, options.nHeads];
        if ~isfield(options, "normalization") || ...
                ~isequal(size(options.normalization), expectedNormalizationSize) || ...
                ~isfield(options, "normZ") || options.normZ ~= options.nHeads
            error("mr_compare:StaleDetectorNormalization", ...
                ["The Veriton loader must provide one detector sensitivity plane per head " ...
                 "(16-by-128-by-%d) for the NEMA acquisition. Use the current VeritonCT loader."], ...
                options.nHeads);
        end
    end
    if ~isfield(options, "gFilter") || isempty(options.gFilter) || ...
            ~isfield(options, "gFilterSpacing") || numel(options.gFilterSpacing) ~= 3
        error("mr_compare:MissingVeritonPSF", ...
            ["The current VeritonCT loader must provide gFilter and " ...
             "gFilterSpacing for the projector type 2 PSF."]);
    end
end

if caseName == "XCAT"
    % The XCAT v8 Slurm script uses the Veriton motion/calibration inputs in
    % /scratch/project_462001307/simulations/data/xCAT/xCAT_v5. Its
    % info_Ver2.0.csv records center=(0.78,-25.23) mm, radii=(221.62,158.90)
    % mm, power=2 in vendor x=right/y=up coordinates. Match VeritonCT's
    % vendor-to-OMEGA mapping (x<->y) and keep this scanner ellipse fixed
    % when the reconstruction grid is offset or extended.
    options.ellipseCenterX = -25.23;
    options.ellipseCenterY = 0.78;
    options.ellipseCenterZ = 0;
    options.ellipseRadiusX = 158.90;
    options.ellipseRadiusY = 221.62;
    options.ellipseRadiusZ = options.axial_fov / 2;
    options.ellipsePower = 2;
    options.ellipseParametersDerived = false;
    options.ellipseCenterOffsetApplied = true;
    % loadVeritonData can derive ellipse values from acquisition metadata.
    % XCAT's scanner ellipse is the hardcoded geometry above, so rebuild the
    % mask after applying it rather than retaining a mask made from a
    % different or absent metadata record.
    options.maskBPType = "ellipse";
    options = set_veriton_maskbp_from_ellipse(options);
    expectedMaskSize = [double(options.Nx(1)), double(options.Ny(1)), ...
        double(options.Nz(1))];
    if ~options.useMaskBP || ~isfield(options, "maskBP") || ...
            ~isequal(size(options.maskBP), expectedMaskSize) || ...
            ~any(options.maskBP(:))
        error("mr_compare:XcatEllipseMaskUnavailable", ...
            ["The XCAT suite requires a nonempty full-grid backprojection " ...
             "mask made from its hardcoded scanner ellipse; expected size [%s]."], ...
            num2str(expectedMaskSize));
    end
end

options.beta_temporal = 0.8;
options.temporal_smoothness = false;
options.temporalTV = false;
options.temporalTVsmoothing = 1e-6;
options.use_64bit_atomics = false;

options.name = "veriton_ct_multires_comparison";
options.verbose = 1;
options.implementation = 2;
options.use_device = 0;
options.use_CUDA = ~ismac;
options.use_CPU = false;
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

function value = configured_path(override, caseName, dataKind)
value = string(override);
if strlength(value) > 0
    value = char(value);
    return
end

variableName = "OMEGA_" + upper(string(caseName)) + "_" + upper(string(dataKind)) + "_DIR";
value = string(getenv(char(variableName)));
if strlength(value) == 0 && caseName == "NEMA"
    dataRoot = string(getenv("OMEGA_TOMODATA_ROOT"));
    if strlength(dataRoot) > 0
        if dataKind == "spect"
            value = fullfile(dataRoot, "Veriton", "240430_Patient_20240430", ...
                "Study_1", "Scan_7", "Bed_1");
        else
            value = fullfile(dataRoot, "Veriton", "240430_Patient_20240430", ...
                "Study_1", "Scan_5", "Bed_1", "Report_1");
        end
    end
elseif strlength(value) == 0 && caseName == "XCAT"
    value = string(getenv("OMEGA_XCAT_DATA_DIR"));
    if strlength(value) == 0 && ...
            strlength(string(getenv("OMEGA_XCAT_SPECT_DIR"))) == 0 && ...
            strlength(string(getenv("OMEGA_XCAT_CT_DIR"))) == 0
        helperDir = fileparts(mfilename("fullpath"));
        suiteDir = fileparts(helperDir);
        repoRoot = fileparts(suiteDir);
        v8Archive = fullfile(fileparts(repoRoot), ...
            "lumi_gate_sim", "xcat_210MBq_v8");
        if isfolder(v8Archive)
            value = string(v8Archive);
        end
    end
end
value = char(value);
end
