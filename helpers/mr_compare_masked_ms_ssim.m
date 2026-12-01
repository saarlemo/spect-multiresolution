function value = mr_compare_masked_ms_ssim(reference, estimate, mask, dynamicRange)
%MR_COMPARE_MASKED_MS_SSIM Compute MS-SSIM over masked phantom voxels.

if nargin < 4
    dynamicRange = 1;
end
validateattributes(dynamicRange, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
reference = single(reference);
estimate = single(estimate);
if ~isequal(size(reference), size(estimate))
    error("mr_compare:MSSSIMSizeMismatch", ...
        "Masked MS-SSIM inputs must have matching sizes.");
end
if nargin < 3 || isempty(mask)
    error("mr_compare:PhantomMaskRequired", "MS-SSIM requires a phantom mask.");
elseif ~isequal(size(mask), size(reference))
    if numel(mask) == numel(reference)
        mask = reshape(mask, size(reference));
    else
        error("mr_compare:MSSSIMMaskSizeMismatch", ...
            "The phantom mask must match the compared volume size.");
    end
end

dimensions = ndims(reference);
if ~ismember(dimensions, [2 3])
    error("mr_compare:MSSSIMRequiresImageOrVolume", ...
        "Masked MS-SSIM requires a 2-D image or 3-D volume.");
end
finiteMask = isfinite(reference) & isfinite(estimate);
mask = single(logical(mask) & finiteMask);
if ~any(mask(:))
    value = NaN;
    return
end
reference(~isfinite(reference)) = 0;
estimate(~isfinite(estimate)) = 0;

numberOfScales = min(5, ceil(log2(min(size(reference)))) + 1);
weights = gaussian_kernel(numberOfScales, 1);
weights = weights(:);
gaussian = gaussian_kernel(11, 1.5);
c1 = single((0.01 * dynamicRange) ^ 2);
c2 = single((0.03 * dynamicRange) ^ 2);
csValues = zeros(numberOfScales, 1);
ssimValues = zeros(numberOfScales, 1);

for scaleIndex = 1:numberOfScales
    localWeight = separable_gaussian(mask, gaussian);
    safeWeight = max(localWeight, eps("single"));
    localMeanReference = separable_gaussian(reference .* mask, gaussian) ./ safeWeight;
    localMeanEstimate = separable_gaussian(estimate .* mask, gaussian) ./ safeWeight;
    localSecondReference = separable_gaussian(reference .^ 2 .* mask, gaussian) ./ safeWeight;
    localSecondEstimate = separable_gaussian(estimate .^ 2 .* mask, gaussian) ./ safeWeight;
    localCross = separable_gaussian(reference .* estimate .* mask, gaussian) ./ safeWeight;

    meanReferenceSquared = localMeanReference .^ 2;
    meanEstimateSquared = localMeanEstimate .^ 2;
    meanCross = localMeanReference .* localMeanEstimate;
    varianceReference = max(localSecondReference - meanReferenceSquared, 0);
    varianceEstimate = max(localSecondEstimate - meanEstimateSquared, 0);
    covariance = localCross - meanCross;
    contrastStructure = (2 .* covariance + c2) ./ ...
        (varianceReference + varianceEstimate + c2);
    luminance = (2 .* meanCross + c1) ./ ...
        (meanReferenceSquared + meanEstimateSquared + c1);

    weightSum = sum(double(mask(:)));
    csValues(scaleIndex) = sum(double(contrastStructure(:) .* mask(:))) / weightSum;
    ssimValues(scaleIndex) = sum(double(luminance(:) .* contrastStructure(:) .* mask(:))) / weightSum;
    if scaleIndex < numberOfScales
        nextMask = downsample_box(mask);
        denominator = max(nextMask, eps("single"));
        reference = downsample_box(reference .* mask) ./ denominator;
        estimate = downsample_box(estimate .* mask) ./ denominator;
        mask = nextMask;
    end
end

if numberOfScales == 1
    value = ssimValues(1);
    return
end
terms = [max(csValues(1:end - 1), 0) .^ weights(1:end - 1); ...
    max(ssimValues(end), 0) .^ weights(end)];
value = prod(terms);
end

function kernel = gaussian_kernel(numberOfSamples, sigma)
coordinates = (0:numberOfSamples - 1) - (numberOfSamples - 1) / 2;
kernel = exp(-(coordinates .^ 2) ./ (2 * sigma ^ 2));
kernel = single(kernel ./ sum(kernel));
end

function filtered = separable_gaussian(volume, kernel)
filtered = single(volume);
for dimension = 1:ndims(filtered)
    kernelSize = ones(1, ndims(filtered));
    kernelSize(dimension) = numel(kernel);
    before = zeros(1, ndims(filtered));
    after = before;
    before(dimension) = floor(numel(kernel) / 2);
    after(dimension) = numel(kernel) - 1 - before(dimension);
    padded = padarray(filtered, before, "replicate", "pre");
    padded = padarray(padded, after, "replicate", "post");
    filtered = convn(padded, reshape(kernel, kernelSize), "valid");
end
end

function reduced = downsample_box(volume)
reduced = single(volume);
for dimension = 1:ndims(reduced)
    currentIndices = 1:2:size(reduced, dimension);
    nextIndices = min(currentIndices + 1, size(reduced, dimension));
    subscripts = repmat({':'}, 1, ndims(reduced));
    subscripts{dimension} = currentIndices;
    current = reduced(subscripts{:});
    subscripts{dimension} = nextIndices;
    following = reduced(subscripts{:});
    reduced = (current + following) .* single(0.5);
end
end
