function pzTot = mr_compare_assemble_multiresolution_volume(pz, param)
%MR_COMPARE_ASSEMBLE_MULTIRESOLUTION_VOLUME Assemble stored MR cells.

% Projector spacings are stored as single precision.  Reusing dx(1)/dy(1)/dz(1)
% here can move an exact half-voxel FOV ratio just below .5 (e.g.
% 302.58 / 4.920000076 -> 61.499999), causing round() to drop a slab plane.
% Derive the fine-grid spacing from the original FOV and integer dimensions,
% which retain the exact physical spacing used to define the full grid.
if all(isfield(param, ["FOVxOrig" "FOVyOrig" "axialFOVOrig" ...
        "NxOrig" "NyOrig" "NzOrig"]))
    voxelSize = double([param.FOVxOrig, param.FOVyOrig, param.axialFOVOrig]) ./ ...
        double([param.NxOrig, param.NyOrig, param.NzOrig]);
else
    voxelSize = double([param.dx(1), param.dy(1), param.dz(1)]);
end
if all(isfield(param, ["totalFOVxmin" "totalFOVymin" "totalFOVzmin"]))
    fullMin = double([param.totalFOVxmin, param.totalFOVymin, param.totalFOVzmin]);
else
    % MATLAB parameter structs expose each slab's lower physical bound but
    % do not include the aggregate full-FOV minimum fields.
    fullMin = [min(double(param.bx(:))), min(double(param.by(:))), min(double(param.bz(:)))];
end
fullSize = max(round(double([param.NxFull, param.NyFull, param.NzFull])), 1);

pzTot = zeros(fullSize, "like", pz{1});

for ii = 1:numel(pz)
    targetSize = max(round(double([param.FOVa_x(ii), param.FOVa_y(ii), param.axial_fov(ii)]) ./ voxelSize), 1);
    pzApu = pz{ii};
    if ~isequal(size(pzApu), targetSize)
        pzApu = imresize3(pzApu, targetSize, "Method", "nearest");
    end

    firstVoxel = round((double([param.bx(ii), param.by(ii), param.bz(ii)]) - fullMin) ./ voxelSize) + 1;
    lastVoxel = firstVoxel + targetSize - 1;
    [outRanges, inRanges] = clipped_ranges(firstVoxel, lastVoxel, fullSize);
    if all(cellfun(@(range) ~isempty(range), outRanges))
        pzTot(outRanges{1}, outRanges{2}, outRanges{3}) = pzApu(inRanges{1}, inRanges{2}, inRanges{3});
    end
end
end

function [outRanges, inRanges] = clipped_ranges(firstVoxel, lastVoxel, fullSize)
outRanges = cell(1, 3);
inRanges = cell(1, 3);
for dim = 1:3
    outFirst = max(firstVoxel(dim), 1);
    outLast = min(lastVoxel(dim), fullSize(dim));
    if outFirst > outLast
        outRanges{dim} = [];
        inRanges{dim} = [];
    else
        outRanges{dim} = outFirst:outLast;
        inFirst = outFirst - firstVoxel(dim) + 1;
        inLast = inFirst + numel(outRanges{dim}) - 1;
        inRanges{dim} = inFirst:inLast;
    end
end
end
