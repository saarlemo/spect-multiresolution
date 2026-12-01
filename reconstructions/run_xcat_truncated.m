function outputFile = run_xcat_truncated()
%RUN_XCAT_TRUNCATED Reconstruct XCAT using truncated image volumes.
% Configure data paths through the environment and OMEGA options below.

reconstructionDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(reconstructionDir);
addpath(suiteDir);
setup_multiresolution_comparison();
caseName = "XCAT";
packageFile = mr_compare_package_file(suiteDir, caseName);

% Input paths: set these environment variables or replace them with paths.
spectPath = string(getenv("OMEGA_XCAT_SPECT_DIR"));
ctPath = string(getenv("OMEGA_XCAT_CT_DIR"));
if strlength(spectPath) == 0, spectPath = string(getenv("OMEGA_XCAT_DATA_DIR")); end
if strlength(ctPath) == 0, ctPath = string(getenv("OMEGA_XCAT_DATA_DIR")); end

outputDir = string(getenv("OMEGA_XCAT_RESULTS_DIR"));
if strlength(outputDir) == 0
    outputDir = fullfile(fileparts(suiteDir), "MultiResResults_XCAT_256fov_8i12s");
end
groundTruthFile = string(getenv("OMEGA_XCAT_GROUND_TRUTH_FILE"));
if strlength(groundTruthFile) == 0
    if strlength(packageFile) > 0
        groundTruthFile = packageFile;
    else
        groundTruthFile = fullfile(outputDir, "XCAT_attenuation_map.mat");
    end
end
if strlength(packageFile) == 0 && (~isfolder(spectPath) || ~isfolder(ctPath))
    error("Set the XCAT SPECT and CT paths in this file or through the environment variables above.");
end
if ~isfile(groundTruthFile)
    error("Ground truth file not found: %s", groundTruthFile);
end
lvMaskFile = string(getenv("OMEGA_XCAT_CNR_MASK_FILE"));
if strlength(lvMaskFile) == 0
    lvMaskFile = packageFile;
end
if strlength(lvMaskFile) == 0 || ~isfile(lvMaskFile)
    error("mr_compare:XcatLvMaskRequired", ...
        "Set OMEGA_XCAT_CNR_MASK_FILE to an existing LV wall/cavity mask before reconstruction.");
end
if ~isfolder(outputDir), mkdir(outputDir); end

% Scanner, geometry, correction, projector and OSEM options.
options = struct();
options.fpath = char(spectPath);
options.fpathCT = char(ctPath);
options.SPECT = true;
options.machine_name = "Veriton-CT";
options.nHeads = 12;
options.CORtoDetectorSurface = 10.56;
options.cr_p = 9.525;
options.dPitchX = 2.46;
options.dPitchY = 2.46;
options.nRowsD = 16;
options.nColsD = 128;

options.Nx = 48;
options.Ny = 48;
options.Nz = 48;
% Shift the XCAT high-resolution ROI down by two and left by three
% coarsest (8x) voxel widths in the transverse plane. Keep its axial
% source region fixed. These offsets remain aligned to the 8-pitch
% multiresolution lattice.
options.oOffsetX = 8 * options.dPitchX;
options.oOffsetY = -16 * options.dPitchY;
options.oOffsetZ = 14 * options.dPitchY;
options.normalization_correction = false;
options.useMaskFP = false;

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
% The XCAT ROI is 48 voxels wide in each direction and the extended grid
% is 256 voxels wide. Its 104-voxel half-margin is divisible by 8, so
% phase each extended-grid slab boundary on the 8-voxel lattice. The
% axial ROI location remains fixed while the extended grid is shifted by
% 16 pitches to align its slab boundary.
options.eFOVShift = [8 * options.dPitchX, ...
    -8 * options.dPitchY, -16 * options.dPitchY];
options.useMultiResolutionVolumes = true;
options.multiResolutionScale = 1 / 4;
% Expand both axes to the declared 256-voxel image volume before loading
% attenuation and the backprojection mask on that same grid.
options.transaxialEFOV = true;
options.axialEFOV = true;
options.eFOVLengthTransaxial = ((256 - double(options.Nx)) / 2 + 1e-6) / double(options.Nx);
options.eFOVLengthAxial = ((256 - double(options.Nz)) / 2 + 1e-6) / double(options.Nz);
options = CTEFOVCorrection(options);
options.storeMultiResolution = true;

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

options.attenuation_correction = true;
options.CT_attenuation = true;
% Limit both acquisitions' backprojection updates to the scanner ellipse.
options.useMaskBP = true;
options.maskBPType = "ellipse";
options.scatter_correction = true;
% Match the peak and lower scatter channels saved by xcat_210MBq_v8.
% That simulation does not save an upper scatter channel.
options.eWin = [129.5924987793 150.60751342773];
options.eWinL = [108.57749938965 129.5924987793];
options.eWinU = [];
options.corrections_during_reconstruction = true;

options.colL = 14.05;
options.colR = 1.03 / 2;
options.colD = 0.1;
options.iR = 3.8;
options.colFxy = inf;
options.colFz = inf;
options.nRays = 1;
options.projector_type = mr_compare_projector_type();

options.partitions = 1;
if strlength(packageFile) > 0
    options = mr_compare_apply_package(options, packageFile);
else
    options = loadVeritonData(options);
    % The loader attaches the ODRT filter even when a different projector
    % is selected. OMEGA accepts this custom filter only for type 2.
    if ~ismember(options.projector_type, [2 12 21 22])
        if isfield(options, "gFilter"), options = rmfield(options, "gFilter"); end
        if isfield(options, "gFilterSpacing"), options = rmfield(options, "gFilterSpacing"); end
    end
    if ~options.attenuation_correction || ~options.CT_attenuation || ...
            ~isfield(options, "veritonAttenuationDomain") || ...
            string(options.veritonAttenuationDomain) ~= "image"
        error("mr_compare:ImageAttenuationUnavailable", ...
            ["The Veriton loader did not retain image-domain attenuation for %s. " ...
             "Check that the CT or MetaImage attenuation input is readable."], caseName);
    end
    if ismember(options.projector_type, [2 12 21 22]) && (~isfield(options, "gFilter") || isempty(options.gFilter) || ...
            ~isfield(options, "gFilterSpacing") || numel(options.gFilterSpacing) ~= 3)
        error("mr_compare:MissingVeritonPSF", ...
            "The current VeritonCT loader must provide gFilter and gFilterSpacing for the projector type 2 PSF.");
    end
end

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
if strlength(packageFile) == 0
    options.maskBPType = "ellipse";
    options = set_veriton_maskbp_from_ellipse(options);
end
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
% Full image volume at the ROI voxel spacing. It is also used to calibrate
% the projection operator against the full ground-truth activity volume.
baseOptions = options;
fullOptions = baseOptions;
fullOptions.useEFOV = false;
fullOptions.useMultiResolutionVolumes = false;
fullOptions.storeMultiResolution = false;
fullOptions.FOVa_x = baseOptions.eFOVSize(1);
fullOptions.FOVa_y = baseOptions.eFOVSize(2);
fullOptions.axial_fov = baseOptions.eFOVSize(3);
fullOptions.oOffsetX = baseOptions.oOffsetX + baseOptions.eFOVShift(1);
fullOptions.oOffsetY = baseOptions.oOffsetY + baseOptions.eFOVShift(2);
fullOptions.oOffsetZ = baseOptions.oOffsetZ + baseOptions.eFOVShift(3);
voxelSize = double([baseOptions.FOVxOrig, baseOptions.FOVyOrig, baseOptions.axialFOVOrig]) ./ ...
    double([baseOptions.NxOrig, baseOptions.NyOrig, baseOptions.NzOrig]);
fullOptions.Nx = uint32(round(double(fullOptions.FOVa_x) / voxelSize(1)));
fullOptions.Ny = uint32(round(double(fullOptions.FOVa_y) / voxelSize(2)));
fullOptions.Nz = uint32(round(double(fullOptions.axial_fov) / voxelSize(3)));
fullOptions.x0 = ones(double(fullOptions.Nx), double(fullOptions.Ny), double(fullOptions.Nz), "single");

% Load the reference and calibrate the same full-data projector for this run.
referenceConfig = struct("groundTruthFile", groundTruthFile, ...
    "groundTruthVariable", "ground_truth", "groundTruthInterpolation", "linear", ...
    "groundTruthFillValue", 0);
reference = mr_compare_load_ground_truth(referenceConfig, baseOptions, fullOptions);
[baseOptions, calibration] = mr_compare_projection_calibration(baseOptions, fullOptions, reference);
fullOptions.global_correction_factor = baseOptions.global_correction_factor;
fullOptions.mrCompareProjectionCalibration = calibration;

% Model-specific geometry. All lengths are in mm.
options = baseOptions;
options.useEFOV = false;
options.useMultiResolutionVolumes = false;
options.storeMultiResolution = false;
options.FOVa_x = baseOptions.FOVxOrig;
options.FOVa_y = baseOptions.FOVyOrig;
options.axial_fov = baseOptions.axialFOVOrig;
options.Nx = uint32(baseOptions.NxOrig);
options.Ny = uint32(baseOptions.NyOrig);
options.Nz = uint32(baseOptions.NzOrig);
if isfield(options, "vaimennus") && ~isempty(options.vaimennus)
    options.vaimennus = crop_attenuation(options.vaimennus, baseOptions, fullOptions);
end
if isfield(options, "maskBP") && (iscell(options.maskBP) || numel(options.maskBP) > 1)
    fullSize = double([baseOptions.Nx(1), baseOptions.Ny(1), baseOptions.Nz(1)]);
    roiSize = double([options.Nx(1), options.Ny(1), options.Nz(1)]);
    options.maskBP = mr_compare_crop_backprojection_mask(options.maskBP, ...
        reference.highResolutionRegion, fullSize, roiSize);
end
options.x0 = ones(double(options.Nx), double(options.Ny), double(options.Nz), "single");

% Reconstruction checkpoints are one-based here; OMEGA uses zero-based saveNIter.
options.Niter = uint32(8);
options.save_iter = false;
options.saveNIter = uint32(0:7);
options.storeFP = false;
options.verbose = 2;
fprintf("Running XCAT truncated reconstruction\n");
tStart = tic;
if exist("reconstructions_mainSPECT", "file") == 2
    [pz, recPar, opt, fp] = reconstructions_mainSPECT(options);
else
    [pz, recPar, opt, fp] = reconstructions_main(options);
end
reconstructionParameters = opt.param;
wallClockSeconds = toc(tStart);
outputFile = fullfile(outputDir, "xcat_truncated_reconstruction.mat");
save(outputFile, "pz", "recPar", "reconstructionParameters", "fp", "options", "calibration", ...
    "reference", "wallClockSeconds", "-v7.3");
% Evaluate 3-D MS-SSIM, hot/cold CNR, and full-data likelihood at each checkpoint.
[metrics, runInfo] = mr_compare_run_metrics(pz, opt, options, baseOptions, ...
    fullOptions, reference, caseName, "truncated", NaN, lvMaskFile);
save(outputFile, "metrics", "runInfo", "-append");
fprintf("Saved reconstruction to %s\n", outputFile);
end

function attenuation = crop_attenuation(attenuation, highParam, fullParam)
if iscell(attenuation)
    for frame = 1:numel(attenuation)
        attenuation{frame} = crop_attenuation_frame(attenuation{frame}, highParam, fullParam);
    end
else
    attenuation = crop_attenuation_frame(attenuation, highParam, fullParam);
end
end

function cropped = crop_attenuation_frame(attenuation, highParam, fullParam)
if isempty(attenuation) || isscalar(attenuation)
    cropped = attenuation;
    return
end

fullSize = double([fullParam.Nx(1), fullParam.Ny(1), fullParam.Nz(1)]);
truncatedSize = double([highParam.NxOrig, highParam.NyOrig, highParam.NzOrig]);
attenuationSize = double([size(attenuation, 1), size(attenuation, 2), size(attenuation, 3)]);

if isvector(attenuation)
    if numel(attenuation) == prod(fullSize)
        attenuation = reshape(attenuation, fullSize);
        attenuationSize = fullSize;
    elseif numel(attenuation) == prod(truncatedSize)
        cropped = reshape(attenuation, truncatedSize);
        return
    else
        error("mr_compare:AttenuationSize", ...
            "Cannot map %d attenuation values to full grid [%s] or ROI [%s].", ...
            numel(attenuation), num2str(fullSize), num2str(truncatedSize));
    end
end

if isequal(attenuationSize, truncatedSize)
    cropped = attenuation;
elseif isequal(attenuationSize, fullSize)
    if ndims(attenuation) <= 3
        cropped = mr_compare_crop_high_resolution_region(attenuation, highParam, fullParam);
    else
        frameCount = size(attenuation, 4);
        cropped = zeros([truncatedSize, frameCount], "like", attenuation);
        for frame = 1:frameCount
            cropped(:, :, :, frame) = mr_compare_crop_high_resolution_region( ...
                attenuation(:, :, :, frame), highParam, fullParam);
        end
    end
else
    error("mr_compare:AttenuationSize", ...
        "Attenuation size [%s] matches neither full grid [%s] nor ROI [%s].", ...
        num2str(attenuationSize), num2str(fullSize), num2str(truncatedSize));
end
end
