function options = mr_compare_make_ground_truth_options(baseOptions, cfg)
%MR_COMPARE_MAKE_GROUND_TRUTH_OPTIONS Conventional full-FOV high-res model.

options = baseOptions;
options.useEFOV = false;
options.useMultiResolutionVolumes = false;
options.storeMultiResolution = false;
options.FOVa_x = baseOptions.eFOVSize(1);
options.FOVa_y = baseOptions.eFOVSize(2);
options.axial_fov = baseOptions.eFOVSize(3);
options.oOffsetX = baseOptions.oOffsetX + baseOptions.eFOVShift(1);
options.oOffsetY = baseOptions.oOffsetY + baseOptions.eFOVShift(2);
options.oOffsetZ = baseOptions.oOffsetZ + baseOptions.eFOVShift(3);

dx = double(baseOptions.FOVxOrig) / double(baseOptions.NxOrig);
dy = double(baseOptions.FOVyOrig) / double(baseOptions.NyOrig);
dz = double(baseOptions.axialFOVOrig) / double(baseOptions.NzOrig);
options.Nx = uint32(round(double(options.FOVa_x) / dx));
options.Ny = uint32(round(double(options.FOVa_y) / dy));
options.Nz = uint32(round(double(options.axial_fov) / dz));

options.Niter = uint32(cfg.groundTruthIterations);
options.save_iter = false;
saveIterations = unique([cfg.comparisonIterations(:); cfg.groundTruthIterations]);
saveIterations = saveIterations(saveIterations >= 1 & saveIterations <= cfg.groundTruthIterations);
options.saveNIter = uint32(saveIterations(:)' - 1);
options = set_osem_only(options);
options.x0 = mr_compare_initial_value(options, baseOptions, "full");
end
