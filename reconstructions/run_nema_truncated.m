function outputFile = run_nema_truncated()
%RUN_NEMA_TRUNCATED Reconstruct NEMA using truncated image volumes.
% Configure data paths through the environment and OMEGA options below.

reconstructionDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(reconstructionDir);
addpath(suiteDir);
setup_multiresolution_comparison();
caseName = "NEMA";
packageFile = mr_compare_package_file(suiteDir, caseName);

% Input paths: set these environment variables or replace them with paths.
spectPath = string(getenv("OMEGA_NEMA_SPECT_DIR"));
ctPath = string(getenv("OMEGA_NEMA_CT_DIR"));
dataRoot = string(getenv("OMEGA_TOMODATA_ROOT"));
if strlength(dataRoot) > 0
    if strlength(spectPath) == 0
        spectPath = fullfile(dataRoot, "Veriton", "240430_Patient_20240430", "Study_1", "Scan_7", "Bed_1");
    end
    if strlength(ctPath) == 0
        ctPath = fullfile(dataRoot, "Veriton", "240430_Patient_20240430", "Study_1", "Scan_5", "Bed_1", "Report_1");
    end
end

outputDir = string(getenv("OMEGA_NEMA_RESULTS_DIR"));
if strlength(outputDir) == 0
    outputDir = fullfile(fileparts(suiteDir), "MultiResResults_NEMA_256fov_8i12s_normalized");
end
groundTruthFile = string(getenv("OMEGA_NEMA_GROUND_TRUTH_FILE"));
if strlength(groundTruthFile) == 0
    if strlength(packageFile) > 0
        groundTruthFile = packageFile;
    else
        groundTruthFile = fullfile(outputDir, "NEMA_attenuation_map.mat");
    end
end
if strlength(packageFile) == 0 && (~isfolder(spectPath) || ~isfolder(ctPath))
    error("Set the NEMA SPECT and CT paths in this file or through the environment variables above.");
end
if ~isfile(groundTruthFile)
    error("Ground truth file not found: %s", groundTruthFile);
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
% Keep the ROI at its requested physical location while phasing the
% extended grid so the ROI lower boundary is offset by [12, 13, 15]
% coarse cells from the extended-grid lower boundary. With a 256-pitch
% extended FOV and ROI dimensions
% [32, 32, 24] pitches, this makes every multi-resolution slab boundary
% land on the 8-pitch lattice, avoiding assembly shifts at 2x/4x/8x.
options.eFOVShift = [16 * options.dPitchX, ...
    8 * options.dPitchY, -4 * options.dPitchY];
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


options.attenuation_correction = true;
options.CT_attenuation = true;
% Limit both acquisitions' backprojection updates to the scanner ellipse.
options.useMaskBP = true;
options.maskBPType = "ellipse";
options.scatter_correction = true;
options.eWin = [130 151];
options.eWinL = [111 130];
options.eWinU = [151 168];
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
    if ~options.attenuation_correction || ~options.CT_attenuation || ...
            ~isfield(options, "veritonAttenuationDomain") || ...
            string(options.veritonAttenuationDomain) ~= "image"
        error("mr_compare:ImageAttenuationUnavailable", ...
            ["The Veriton loader did not retain image-domain attenuation for %s. " ...
             "Check that the CT or MetaImage attenuation input is readable."], caseName);
    end
    if options.normalization_correction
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
    if ismember(options.projector_type, [2 12 21 22]) && (~isfield(options, "gFilter") || isempty(options.gFilter) || ...
            ~isfield(options, "gFilterSpacing") || numel(options.gFilterSpacing) ~= 3)
        error("mr_compare:MissingVeritonPSF", ...
            "The current VeritonCT loader must provide gFilter and gFilterSpacing for the projector type 2 PSF.");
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
fprintf("Running NEMA truncated reconstruction\n");
tStart = tic;
if exist("reconstructions_mainSPECT", "file") == 2
    [pz, recPar, opt, fp] = reconstructions_mainSPECT(options);
else
    [pz, recPar, opt, fp] = reconstructions_main(options);
end
reconstructionParameters = opt.param;
wallClockSeconds = toc(tStart);
outputFile = fullfile(outputDir, "nema_truncated_reconstruction.mat");
save(outputFile, "pz", "recPar", "reconstructionParameters", "fp", "options", "calibration", ...
    "reference", "wallClockSeconds", "-v7.3");
% Evaluate 3-D MS-SSIM, hot/cold CNR, and full-data likelihood at each checkpoint.
[metrics, runInfo] = mr_compare_run_metrics(pz, opt, options, baseOptions, ...
    fullOptions, reference, caseName, "truncated", NaN);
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
