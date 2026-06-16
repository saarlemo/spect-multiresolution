function sliceData = mr_compare_full_recon_slice(fullVolume, highRegion, cfg, reconstructionIteration)
%MR_COMPARE_FULL_RECON_SLICE Extract full-FOV slice data with high-res bounds.

sliceDim = double(cfg.sliceDimension);
if ~isscalar(sliceDim) || sliceDim < 1 || sliceDim > 3
    error("cfg.sliceDimension must be 1, 2, or 3.");
end

regionRanges = {double(highRegion.x), double(highRegion.y), double(highRegion.z)};
highSize = cellfun(@(range) range(2) - range(1) + 1, regionRanges);

highSliceIndex = cfg.sliceIndex;
if isempty(highSliceIndex)
    highSliceIndex = round(highSize(sliceDim) / 2);
else
    highSliceIndex = round(double(highSliceIndex));
end
if ~isscalar(highSliceIndex) || highSliceIndex < 1
    error("cfg.sliceIndex must be empty or a positive scalar slice index.");
end
if highSliceIndex > highSize(sliceDim)
    warning("mr_compare:FullReconSliceClamped", ...
        "cfg.sliceIndex (%d) exceeds high-resolution size (%d) in dimension %d; using %d.", ...
        highSliceIndex, highSize(sliceDim), sliceDim, highSize(sliceDim));
    highSliceIndex = highSize(sliceDim);
end

fullSliceIndex = regionRanges{sliceDim}(1) + highSliceIndex - 1;
sliceData = struct();
sliceData.image = extract_slice(fullVolume, sliceDim, fullSliceIndex);
sliceData.highResolutionRectangle = high_resolution_rectangle(highRegion, sliceDim);
sliceData.sliceDimension = sliceDim;
sliceData.highResolutionSliceIndex = highSliceIndex;
sliceData.fullFovSliceIndex = fullSliceIndex;
sliceData.reconstructionIteration = double(reconstructionIteration);
end

function rect = high_resolution_rectangle(highRegion, sliceDim)
switch sliceDim
    case 1
        rowRange = double(highRegion.z);
        columnRange = double(highRegion.y);
    case 2
        rowRange = double(highRegion.z);
        columnRange = double(highRegion.x);
    otherwise
        rowRange = double(highRegion.x);
        columnRange = double(highRegion.y);
end

rect = [columnRange(1) - 0.5, rowRange(1) - 0.5, ...
    columnRange(2) - columnRange(1) + 1, rowRange(2) - rowRange(1) + 1];
end

function img = extract_slice(volume, sliceDim, sliceIndex)
switch sliceDim
    case 1
        img = squeeze(volume(sliceIndex, :, :))';
    case 2
        img = squeeze(volume(:, sliceIndex, :))';
    otherwise
        img = squeeze(volume(:, :, sliceIndex));
end
end
