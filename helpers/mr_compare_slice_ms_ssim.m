function records = mr_compare_slice_ms_ssim(reference, estimate, modelName, iteration, factor, sliceDimension)
%MR_COMPARE_SLICE_MS_SSIM Compute one 2-D MS-SSIM value per volume slice.

if exist("multissim", "file") ~= 2
    error("mr_compare:SliceMSSSIMUnavailable", ...
        "MATLAB's multissim function is required for slice-wise MS-SSIM.");
end

sliceDimension = double(sliceDimension);
if ~isscalar(sliceDimension) || ~ismember(sliceDimension, 1:3)
    error("mr_compare:InvalidSliceMetricDimension", ...
        "sliceDimension must be 1, 2, or 3.");
end

reference = single(reference);
estimate = single(estimate);
referenceSize = [size(reference, 1) size(reference, 2) size(reference, 3)];
if ~isequal(referenceSize, [size(estimate, 1) size(estimate, 2) size(estimate, 3)])
    estimate = imresize3(estimate, referenceSize, "Method", "nearest");
end

inPlaneDimensions = setdiff(1:3, sliceDimension, "stable");
permutation = [inPlaneDimensions sliceDimension];
reference = permute(reference, permutation);
estimate = permute(estimate, permutation);
numberOfSlices = size(reference, 3);
records = cell(numberOfSlices, 1);

for sliceIndex = 1:numberOfSlices
    referenceSlice = reference(:, :, sliceIndex);
    estimateSlice = estimate(:, :, sliceIndex);
    finiteMask = isfinite(referenceSlice) & isfinite(estimateSlice);
    if ~any(finiteMask(:))
        value = NaN;
    else
        referenceSlice(~isfinite(referenceSlice)) = 0;
        estimateSlice(~isfinite(estimateSlice)) = 0;
        value = double(multissim(referenceSlice, estimateSlice));
    end
    records{sliceIndex} = struct( ...
        "referenceType", "true_ground_truth", ...
        "model", string(modelName), ...
        "iteration", double(iteration), ...
        "voxelFactor", double(factor), ...
        "sliceDimension", sliceDimension, ...
        "sliceIndex", double(sliceIndex), ...
        "slice_ms_ssim", value);
end
end
