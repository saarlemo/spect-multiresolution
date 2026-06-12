function options = mr_compare_make_naive_options(baseOptions, cfg)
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

saveIterations = mr_compare_method_save_iterations(cfg);
options.Niter = uint32(max(saveIterations));
options.save_iter = false;
options.saveNIter = uint32(saveIterations(:)' - 1);
options = set_osem_only(options);
options.x0 = mr_compare_initial_value(options, baseOptions, "truncated");
end
