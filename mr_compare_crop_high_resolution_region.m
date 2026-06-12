function [cropped, region] = mr_compare_crop_high_resolution_region(fullVolume, highParam, fullParam)
%MR_COMPARE_CROP_HIGH_RESOLUTION_REGION Crop full FOV to high-res FOV.
%
% The crop is computed from physical coordinates, not eFOVShift_N* index
% conventions. This keeps the ground-truth crop aligned with the
% multiresolution primary volume even when the high-resolution FOV is
% shifted axially.

if nargin < 3 || isempty(fullParam)
    fullParam = highParam;
end

fullSize = double([size(fullVolume, 1), size(fullVolume, 2), size(fullVolume, 3)]);
highSize = double([highParam.NxOrig, highParam.NyOrig, highParam.NzOrig]);

fullFov = double([fullParam.FOVa_x(1), fullParam.FOVa_y(1), fullParam.axial_fov(1)]);
highFov = double([highParam.FOVxOrig, highParam.FOVyOrig, highParam.axialFOVOrig]);
fullOffset = double([fullParam.oOffsetX, fullParam.oOffsetY, fullParam.oOffsetZ]);
highOffset = double([highParam.oOffsetX, highParam.oOffsetY, highParam.oOffsetZ]);

voxelSize = fullFov ./ fullSize;
fullMin = fullOffset - fullFov / 2;
highMin = highOffset - highFov / 2;

firstVoxel = round((highMin - fullMin) ./ voxelSize) + 1;
lastVoxel = firstVoxel + highSize - 1;

if any(firstVoxel < 1) || any(lastVoxel > fullSize)
    error("High-resolution crop [%s]-[%s] is outside full-FOV volume size [%s].", ...
        num2str(firstVoxel), num2str(lastVoxel), num2str(fullSize));
end

cropped = fullVolume(firstVoxel(1):lastVoxel(1), firstVoxel(2):lastVoxel(2), firstVoxel(3):lastVoxel(3));
region = struct( ...
    "x", [firstVoxel(1) lastVoxel(1)], ...
    "y", [firstVoxel(2) lastVoxel(2)], ...
    "z", [firstVoxel(3) lastVoxel(3)], ...
    "fullMinMm", fullMin, ...
    "highMinMm", highMin, ...
    "voxelSizeMm", voxelSize);
end
