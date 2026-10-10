function croppedMask = mr_compare_crop_backprojection_mask(maskBP, region, fullSize, croppedSize)
%MR_COMPARE_CROP_BACKPROJECTION_MASK Crop a full-FOV BP mask to an image ROI.
%
% The Veriton loader creates maskBP on the image grid active while data is
% loaded. In the multiresolution comparison this is the full EFOV grid, so
% the conventional truncated reconstruction must receive the physically
% aligned high-resolution portion of that mask.

fullSize = normalize_size(fullSize, "fullSize");
croppedSize = normalize_size(croppedSize, "croppedSize");
validate_region(region, fullSize, croppedSize);

if iscell(maskBP)
    croppedMask = maskBP;
    for tt = 1:numel(maskBP)
        croppedMask{tt} = crop_one_mask(maskBP{tt}, region, fullSize, croppedSize);
    end
else
    croppedMask = crop_one_mask(maskBP, region, fullSize, croppedSize);
end
end

function cropped = crop_one_mask(mask, region, fullSize, croppedSize)
if isempty(mask) || isscalar(mask)
    cropped = mask;
    return
end

elementCount = numel(mask);
cropped2D = prod(croppedSize(1:2));
cropped3D = prod(croppedSize);
full2D = prod(fullSize(1:2));
full3D = prod(fullSize);

if elementCount == cropped2D
    cropped = reshape(mask, croppedSize(1:2));
elseif elementCount == cropped3D
    cropped = reshape(mask, croppedSize);
elseif elementCount == full2D
    mask = reshape(mask, fullSize(1:2));
    cropped = mask(region.x(1):region.x(2), region.y(1):region.y(2));
elseif elementCount == full3D
    mask = reshape(mask, fullSize);
    cropped = mask( ...
        region.x(1):region.x(2), ...
        region.y(1):region.y(2), ...
        region.z(1):region.z(2));
else
    error("mr_compare:BackprojectionMaskSize", ...
        ["Cannot map a backward projection mask with %d elements from " ...
        "full-FOV size [%s] to truncated size [%s]."], ...
        elementCount, num2str(fullSize), num2str(croppedSize));
end

cropped = uint8(cropped ~= 0);
end

function value = normalize_size(value, argumentName)
value = double(value(:)');
if numel(value) ~= 3 || any(~isfinite(value)) || any(value < 1) || any(value ~= round(value))
    error("mr_compare:InvalidMaskGeometry", ...
        "%s must contain three positive integer dimensions.", argumentName);
end
end

function validate_region(region, fullSize, croppedSize)
required = ["x", "y", "z"];
for dimension = 1:numel(required)
    name = required(dimension);
    if ~isstruct(region) || ~isfield(region, name)
        error("mr_compare:InvalidMaskRegion", ...
            "The crop region is missing the '%s' index range.", name);
    end
    indices = double(region.(name));
    if numel(indices) ~= 2 || any(indices ~= round(indices)) ...
            || indices(1) < 1 || indices(2) > fullSize(dimension) ...
            || indices(2) < indices(1)
        error("mr_compare:InvalidMaskRegion", ...
            "The crop region '%s' is invalid for full-FOV size [%s].", ...
            name, num2str(fullSize));
    end
end

regionSize = [diff(double(region.x)) + 1, ...
    diff(double(region.y)) + 1, diff(double(region.z)) + 1];
if any(regionSize ~= croppedSize)
    error("mr_compare:InvalidMaskRegion", ...
        "Crop region size [%s] does not match truncated size [%s].", ...
        num2str(regionSize), num2str(croppedSize));
end
end
