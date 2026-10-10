function [cropped, region] = mr_compare_crop_high_resolution_region(fullVolume, highParam, fullParam, interpolationMethod)
%MR_COMPARE_CROP_HIGH_RESOLUTION_REGION Crop full FOV to high-res FOV.
%
% Samples are placed on the exact physical voxel-center grid of the primary
% high-resolution volume. The two grids can differ by a fractional voxel
% when a shifted slab is centered between full-FOV voxel centers; rounding
% that offset would silently compare different z planes.

if nargin < 3 || isempty(fullParam)
    fullParam = highParam;
end
if nargin < 4 || isempty(interpolationMethod)
    interpolationMethod = "linear";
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

fullCenters = fullMin + voxelSize / 2;
highSpacing = highFov ./ highSize;
highCenters = highMin + highSpacing / 2;
sourceCoordinates = cell(1, 3);
for dimension = 1:3
    targetCenters = highCenters(dimension) + (0:highSize(dimension)-1) .* highSpacing(dimension);
    sourceCoordinates{dimension} = (targetCenters - fullCenters(dimension)) ./ voxelSize(dimension) + 1;
end

nearestCoordinates = cellfun(@round, sourceCoordinates, 'UniformOutput', false);
firstVoxel = cellfun(@(values) values(1), nearestCoordinates);
lastVoxel = cellfun(@(values) values(end), nearestCoordinates);
if any(firstVoxel < 1) || any(lastVoxel > fullSize)
    error("High-resolution crop [%s]-[%s] is outside full-FOV volume size [%s].", ...
        num2str(firstVoxel), num2str(lastVoxel), num2str(fullSize));
end

aligned = true;
for dimension = 1:3
    aligned = aligned && all(abs(sourceCoordinates{dimension} - nearestCoordinates{dimension}) < 1e-8);
end
if aligned
    cropped = fullVolume( ...
        firstVoxel(1):lastVoxel(1), ...
        firstVoxel(2):lastVoxel(2), ...
        firstVoxel(3):lastVoxel(3));
else
    [xq, yq, zq] = ndgrid(sourceCoordinates{1}, sourceCoordinates{2}, sourceCoordinates{3});
    cropped = interpn(single(fullVolume), xq, yq, zq, char(interpolationMethod), 0);
    if isa(fullVolume, 'single')
        cropped = single(cropped);
    elseif isinteger(fullVolume)
        cropped = cast(cropped, class(fullVolume));
    end
end
region = struct( ...
    "x", [firstVoxel(1) lastVoxel(1)], ...
    "y", [firstVoxel(2) lastVoxel(2)], ...
    "z", [firstVoxel(3) lastVoxel(3)], ...
    "fullMinMm", fullMin, ...
    "highMinMm", highMin, ...
    "voxelSizeMm", voxelSize, ...
    "sourceVoxelCoordinates", {sourceCoordinates}, ...
    "alignmentResidualVoxels", (highMin - fullMin) ./ voxelSize - round((highMin - fullMin) ./ voxelSize));
end
