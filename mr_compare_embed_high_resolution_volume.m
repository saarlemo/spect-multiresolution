function fullVolume = mr_compare_embed_high_resolution_volume(highVolume, highRegion, fullParam)
%MR_COMPARE_EMBED_HIGH_RESOLUTION_VOLUME Zero-pad a high-resolution ROI into full FOV.

fullSize = double([fullParam.Nx, fullParam.Ny, fullParam.Nz]);
fullVolume = zeros(fullSize, "like", highVolume);

xRange = double(highRegion.x(1)):double(highRegion.x(2));
yRange = double(highRegion.y(1)):double(highRegion.y(2));
zRange = double(highRegion.z(1)):double(highRegion.z(2));
targetSize = [numel(xRange), numel(yRange), numel(zRange)];

if ~isequal(size(highVolume), targetSize)
    if numel(highVolume) == prod(targetSize)
        highVolume = reshape(highVolume, targetSize);
    else
        error("High-resolution volume size [%s] does not match high-resolution region size [%s].", ...
            num2str(size(highVolume)), num2str(targetSize));
    end
end

fullVolume(xRange, yRange, zRange) = highVolume;
end
