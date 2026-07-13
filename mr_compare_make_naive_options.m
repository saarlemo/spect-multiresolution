function options = mr_compare_make_naive_options(baseOptions, cfg, highRegion)
%MR_COMPARE_MAKE_NAIVE_OPTIONS Conventional truncated high-res model.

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

if isfield(options, "maskBP") && (iscell(options.maskBP) || numel(options.maskBP) > 1)
    if nargin < 3 || isempty(highRegion)
        fullFovOptions = mr_compare_make_ground_truth_options(baseOptions, cfg);
        highRegion = mr_compare_high_resolution_region(baseOptions, fullFovOptions);
    end
    fullSize = double([baseOptions.Nx(1), baseOptions.Ny(1), baseOptions.Nz(1)]);
    truncatedSize = double([options.Nx(1), options.Ny(1), options.Nz(1)]);
    options.maskBP = mr_compare_crop_backprojection_mask( ...
        options.maskBP, highRegion, fullSize, truncatedSize);
end

saveIterations = mr_compare_method_save_iterations(cfg);
options.Niter = uint32(max(saveIterations));
options.save_iter = false;
options.saveNIter = uint32(saveIterations(:)' - 1);
options = set_osem_only(options);
options.x0 = mr_compare_initial_value(options, baseOptions, "truncated");
end
