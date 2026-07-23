function report = mr_compare_active_unknowns(options, modelName, factor)
%MR_COMPARE_ACTIVE_UNKNOWNS Count active reconstruction unknowns by volume.
%
% The count is derived from the finalized OMEGA backward-projection mask.
% Multiresolution masks are split using the finalized per-volume Nx/Ny/Nz
% dimensions. A conventional 2-D mask is applied to every axial slice.

if nargin < 2 || isempty(modelName)
    modelName = "reconstruction";
end
if nargin < 3 || isempty(factor)
    factor = NaN;
end

param = struct_or_object_value(options, "param");
if isempty(param)
    param = options;
end

required = ["Nx" "Ny" "Nz"];
for fieldName = required
    if isempty(struct_or_object_value(param, fieldName))
        error("mr_compare:ActiveUnknownDimensionsMissing", ...
            "Active-unknown reporting requires options.%s.", fieldName);
    end
end

nx = double(struct_or_object_value(param, "Nx"));
ny = double(struct_or_object_value(param, "Ny"));
nz = double(struct_or_object_value(param, "Nz"));
nx = nx(:)';
ny = ny(:)';
nz = nz(:)';
volumeCount = max([numel(nx), numel(ny), numel(nz)]);
nx = expand_dimensions(nx, volumeCount, "Nx");
ny = expand_dimensions(ny, volumeCount, "Ny");
nz = expand_dimensions(nz, volumeCount, "Nz");
volumeSizes = nx .* ny .* nz;

nMultiVolumes = struct_or_object_value(param, "nMultiVolumes");
if isempty(nMultiVolumes)
    nMultiVolumes = volumeCount - 1;
else
    nMultiVolumes = double(nMultiVolumes(1));
end
if nMultiVolumes + 1 ~= volumeCount
    error("mr_compare:ActiveUnknownVolumeCountMismatch", ...
        "nMultiVolumes=%d does not match %d finalized volume dimensions.", ...
        nMultiVolumes, volumeCount);
end

partitions = partition_count(param);
useMask = logical_scalar(struct_or_object_value(param, "useMaskBP"), false);
maskBP = struct_or_object_value(param, "maskBP");
partitionMasks = normalize_partition_masks( ...
    maskBP, partitions, volumeSizes, nx(1) * ny(1), useMask);

reports = cell(partitions, 1);
for partition = 1:partitions
    activeCounts = active_counts_for_partition( ...
        partitionMasks{partition}, volumeSizes, nx(1) * ny(1), nz(1), useMask);
    methodActive = sum(activeCounts);
    methodTotal = sum(volumeSizes);
    reports{partition} = table( ...
        repmat(string(modelName), volumeCount, 1), ...
        repmat(double(factor), volumeCount, 1), ...
        repmat(double(partition), volumeCount, 1), ...
        (0:nMultiVolumes)', ...
        volume_roles(nMultiVolumes), ...
        activeCounts(:), ...
        volumeSizes(:), ...
        activeCounts(:) ./ volumeSizes(:), ...
        repmat(methodActive, volumeCount, 1), ...
        repmat(methodTotal, volumeCount, 1), ...
        VariableNames=[ ...
            "model" "voxelFactor" "partition" "volumeIndex" "volumeRole" ...
            "activeVoxels" "totalVoxels" "activeFraction" ...
            "methodActiveVoxels" "methodTotalVoxels"]);
end
report = vertcat(reports{:});
end

function values = expand_dimensions(values, volumeCount, fieldName)
if isscalar(values)
    values = repmat(values, 1, volumeCount);
elseif numel(values) ~= volumeCount
    error("mr_compare:ActiveUnknownDimensionMismatch", ...
        "%s contains %d values but %d volumes were expected.", ...
        fieldName, numel(values), volumeCount);
end
if any(~isfinite(values)) || any(values < 1) || any(values ~= round(values))
    error("mr_compare:ActiveUnknownInvalidDimensions", ...
        "%s must contain positive integer dimensions.", fieldName);
end
end

function partitions = partition_count(param)
value = struct_or_object_value(param, "partitions");
if isempty(value)
    partitions = 1;
elseif numel(value) > 1
    partitions = numel(value);
else
    partitions = max(1, double(value(1)));
end
partitions = round(partitions);
end

function masks = normalize_partition_masks(maskBP, partitions, volumeSizes, mainPlaneSize, useMask)
if ~useMask
    masks = repmat({[]}, partitions, 1);
    return
end
if isempty(maskBP)
    error("mr_compare:ActiveUnknownMaskMissing", ...
        "useMaskBP is true, but the finalized options contain no maskBP.");
end
if iscell(maskBP)
    if numel(maskBP) ~= partitions
        error("mr_compare:ActiveUnknownPartitionMaskMismatch", ...
            "Expected %d BP masks, but maskBP contains %d cells.", ...
            partitions, numel(maskBP));
    end
    masks = reshape(maskBP, [], 1);
    return
end

maskBP = maskBP(:);
if isscalar(maskBP)
    masks = repmat({maskBP}, partitions, 1);
    return
end

totalVolumeSize = sum(volumeSizes);
if isscalar(volumeSizes)
    allowedPerPartition = [totalVolumeSize, mainPlaneSize];
else
    allowedPerPartition = totalVolumeSize;
end

perPartition = numel(maskBP) / partitions;
if any(perPartition == allowedPerPartition)
    masks = cell(partitions, 1);
    for partition = 1:partitions
        firstIndex = (partition - 1) * perPartition + 1;
        masks{partition} = maskBP(firstIndex:firstIndex + perPartition - 1);
    end
elseif partitions == 1 && any(numel(maskBP) == allowedPerPartition)
    masks = {maskBP};
else
    error("mr_compare:ActiveUnknownMaskSizeMismatch", ...
        "Finalized maskBP has %d values; expected %s per partition for %d partitions.", ...
        numel(maskBP), strjoin(string(allowedPerPartition), " or "), partitions);
end
end

function activeCounts = active_counts_for_partition(mask, volumeSizes, mainPlaneSize, mainNz, useMask)
if ~useMask
    activeCounts = volumeSizes;
    return
end
if isscalar(mask)
    activeCounts = volumeSizes * double(mask);
    return
end

mask = double(mask(:));
if isscalar(volumeSizes) && numel(mask) == mainPlaneSize
    activeCounts = sum(mask) * mainNz;
    return
end
if numel(mask) ~= sum(volumeSizes)
    error("mr_compare:ActiveUnknownMaskSizeMismatch", ...
        "Finalized maskBP has %d values, but the volume sizes sum to %d.", ...
        numel(mask), sum(volumeSizes));
end

activeCounts = zeros(size(volumeSizes));
offset = 0;
for volumeIndex = 1:numel(volumeSizes)
    indices = offset + (1:volumeSizes(volumeIndex));
    activeCounts(volumeIndex) = sum(mask(indices));
    offset = offset + volumeSizes(volumeIndex);
end
end

function roles = volume_roles(nMultiVolumes)
switch nMultiVolumes
    case 0
        roles = "main";
    case 2
        roles = ["main"; "axial_negative"; "axial_positive"];
    case 4
        roles = [ ...
            "main"; ...
            "transaxial_x_negative"; ...
            "transaxial_x_positive"; ...
            "transaxial_y_negative"; ...
            "transaxial_y_positive"];
    case 6
        roles = [ ...
            "main"; ...
            "axial_negative"; ...
            "axial_positive"; ...
            "transaxial_x_negative"; ...
            "transaxial_x_positive"; ...
            "transaxial_y_negative"; ...
            "transaxial_y_positive"];
    otherwise
        roles = "volume_" + string((0:nMultiVolumes)');
end
end

function value = logical_scalar(value, defaultValue)
if isempty(value)
    value = defaultValue;
else
    value = logical(value(1));
end
end

function value = struct_or_object_value(input, fieldName)
value = [];
if isstruct(input) && isfield(input, fieldName)
    value = input.(fieldName);
elseif isobject(input) && isprop(input, fieldName)
    value = input.(fieldName);
end
end
