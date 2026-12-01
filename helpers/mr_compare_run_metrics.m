function [metrics, runInfo] = mr_compare_run_metrics(pz, projector, options, baseOptions, fullOptions, reference, caseName, model, factor, maskFile)
%MR_COMPARE_RUN_METRICS Evaluate the saved checkpoints from one OMEGA run.

if nargin < 10
    maskFile = string(reference.sourceFile);
end
imageMetrics = ["ms_ssim", "cnr"];
if string(caseName) == "XCAT"
    imageMetrics = ["ms_ssim", "cnr_wall_cavity"];
end
metricConfig = struct("groundTruthFile", maskFile, "cnrMaskVariable", "CNR_mask");
rangeOverride = getenv("OMEGA_" + upper(string(caseName)) + "_MS_SSIM_DYNAMIC_RANGE");
if ~isempty(rangeOverride)
    metricConfig.msSsimDynamicRange = str2double(rangeOverride);
    validateattributes(metricConfig.msSsimDynamicRange, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'});
end
[maskContext, metricConfig] = mr_compare_prepare_cnr_context( ...
    metricConfig, imageMetrics, baseOptions, fullOptions);
if string(caseName) == "NEMA" && ...
        (~any(maskContext.hotSignalMask(:)) || ~any(maskContext.coldSignalMask(:)))
    error("mr_compare:NemaSphereMaskRequired", ...
        "NEMA metrics require both hot (label 1) and cold (label 3) sphere voxels. Regenerate CNR_mask from the matching segmentation.");
end
if string(caseName) == "XCAT" && ...
        (~any(maskContext.hotSignalMask(:)) || ~any(maskContext.coldSignalMask(:)))
    error("mr_compare:XcatLvMaskRequired", ...
        "XCAT metrics require LV wall (label 1) and LV cavity (label 3) voxels.");
end
iterations = double(options.saveNIter(:)') + 1;
records = cell(0, 1);
for iteration = iterations
    if model == "multiresolution"
        image = mr_compare_get_saved_multiresolution_cell(pz, iterations, iteration);
        highVolume = image{1};
    else
        image = mr_compare_get_saved_iteration_volume(pz, iterations, iteration);
        highVolume = image;
        if model == "full_fov"
            highVolume = mr_compare_crop_high_resolution_region(image, baseOptions, fullOptions);
        end
    end
    records{end + 1, 1} = mr_compare_metrics( ...
        reference.highResolutionVolume, highVolume, model, iteration, factor, ...
        imageMetrics, "true_ground_truth", metricConfig); %#ok<AGROW>
    % The truncated model does not use the full measurement volume.
    if model ~= "truncated"
        records{end + 1, 1} = mr_compare_projected_log_likelihood( ...
            projector, image, model, iteration, factor, "log_likelihood", options); %#ok<AGROW>
    end
end
metrics = mr_compare_metric_records_to_table(records);
% Keep the same table schema when the truncated likelihood is unavailable.
if ~ismember("log_likelihood", string(metrics.Properties.VariableNames))
    metrics.log_likelihood = NaN(height(metrics), 1);
end
runInfo = struct("caseName", string(caseName), "model", string(model), ...
    "voxelFactor", double(factor), "groundTruthFile", string(reference.sourceFile), ...
    "maskSourceFile", maskFile, ...
    "referenceVolume", reference.highResolutionVolume, ...
    "highResolutionRegion", reference.highResolutionRegion, ...
    "mask", maskContext.highResolutionMask, ...
    "highGeometry", select_geometry(baseOptions, ...
        ["NxOrig", "NyOrig", "NzOrig", "FOVxOrig", "FOVyOrig", "axialFOVOrig", "oOffsetX", "oOffsetY", "oOffsetZ"]), ...
    "fullGeometry", select_geometry(fullOptions, ...
        ["FOVa_x", "FOVa_y", "axial_fov", "oOffsetX", "oOffsetY", "oOffsetZ"]));
if isfield(metricConfig, "msSsimDynamicRange")
    runInfo.msSsimDynamicRange = metricConfig.msSsimDynamicRange;
end
end

function geometry = select_geometry(options, names)
geometry = struct();
for name = names
    geometry.(name) = options.(name);
end
end
