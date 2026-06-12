function options = mr_compare_make_multiresolution_options(baseOptions, cfg, factor)
%MR_COMPARE_MAKE_MULTIRESOLUTION_OPTIONS Multiresolution EFOV model.

options = baseOptions;
options.useEFOV = true;
options.useMultiResolutionVolumes = true;
% For this comparison we only need the primary high-resolution volume.
% With storeMultiResolution=false, OMEGA still uses the multiresolution
% model internally but saveNIter writes the high-resolution image buffer.
options.storeMultiResolution = false;
options.multiResolutionScale = 1 / double(factor);
options.FOVa_x = baseOptions.eFOVSize(1);
options.FOVa_y = baseOptions.eFOVSize(2);
options.axial_fov = baseOptions.eFOVSize(3);
options.oOffsetX = baseOptions.oOffsetX;
options.oOffsetY = baseOptions.oOffsetY;
options.oOffsetZ = baseOptions.oOffsetZ;

dx = double(baseOptions.FOVxOrig) / double(baseOptions.NxOrig);
dy = double(baseOptions.FOVyOrig) / double(baseOptions.NyOrig);
dz = double(baseOptions.axialFOVOrig) / double(baseOptions.NzOrig);
options.Nx = uint32(round(double(options.FOVa_x) / dx));
options.Ny = uint32(round(double(options.FOVa_y) / dy));
options.Nz = uint32(round(double(options.axial_fov) / dz));

saveIterations = mr_compare_method_save_iterations(cfg);
options.Niter = uint32(max(saveIterations));
options.save_iter = false;
options.saveNIter = uint32(saveIterations(:)' - 1);
options = set_osem_only(options);
options.x0 = mr_compare_initial_value(options, baseOptions, "truncated");
end
