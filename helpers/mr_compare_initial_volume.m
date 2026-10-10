function volume = mr_compare_initial_volume(options, targetSize)
%MR_COMPARE_INITIAL_VOLUME Return options.x0 as a 3D volume.

targetSize = double(targetSize(:)');
if numel(targetSize) ~= 3
    error("targetSize must contain three dimensions.");
end

if ~isfield(options, "x0") || isempty(options.x0)
    volume = ones(targetSize, "single");
    return
end

x0 = options.x0;
if isscalar(x0)
    volume = ones(targetSize, "like", x0) * x0;
elseif isequal(size(x0), targetSize)
    volume = x0;
elseif numel(x0) == prod(targetSize)
    volume = reshape(x0, targetSize);
else
    error("options.x0 with size [%s] cannot be reshaped to target size [%s].", ...
        num2str(size(x0)), num2str(targetSize));
end
end
