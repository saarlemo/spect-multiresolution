function sliceFiles = plot_reconstruction_slices(runFiles, iteration, outputDir)
%PLOT_RECONSTRUCTION_SLICES Plot one saved high-resolution slice per model.
% Run plot_metrics first to verify that the selected runs are compatible.

if nargin < 2 || isempty(iteration), iteration = 4; end
runFiles = string(runFiles(:));
if isempty(runFiles), error("mr_compare:NoRunFiles", "Pass at least one reconstruction output file."); end
if nargin < 3 || strlength(string(outputDir)) == 0, outputDir = fileparts(runFiles(1)); end
if ~isfolder(outputDir), mkdir(outputDir); end
caseVolumes = struct();
for ii = 1:numel(runFiles)
    data = load(runFiles(ii), "pz", "options", "runInfo");
    info = data.runInfo;
    if ii == 1
        firstInfo = info;
    elseif info.caseName ~= firstInfo.caseName ...
            || ~isequaln(info.referenceVolume, firstInfo.referenceVolume) ...
            || ~isequaln(info.highResolutionRegion, firstInfo.highResolutionRegion) ...
            || ~isequaln(info.mask, firstInfo.mask)
        error("mr_compare:IncompatibleRuns", "Runs must use the same case, reference, region, and mask.");
    end
    iterations = double(data.options.saveNIter(:)') + 1;
    volume = mr_compare_get_saved_iteration_volume(data.pz, iterations, iteration);
    if info.model == "full_fov"
        volume = mr_compare_crop_high_resolution_region(volume, info.highGeometry, info.fullGeometry);
        fieldName = "full_fov";
    elseif info.model == "multiresolution"
        fieldName = "multires_" + string(info.voxelFactor) + "x";
    else
        fieldName = "truncated";
    end
    if isfield(caseVolumes, fieldName)
        error("mr_compare:DuplicateRun", "More than one output was supplied for %s.", fieldName);
    end
    caseVolumes.(fieldName) = volume;
end
cfg = struct("outputDir", string(outputDir), "experimentName", upper(firstInfo.caseName), ...
    "sliceDimension", 3, "sliceIndex", [], "slicePlotIteration", iteration);
sliceFiles = mr_compare_save_slices(firstInfo.referenceVolume, caseVolumes, cfg);
end
