function imageHandle = mr_compare_vector_image(ax, imageData, colorLimits)
%MR_COMPARE_VECTOR_IMAGE Render image pixels as vector patch faces.
%
% MATLAB image objects (including imagesc) are embedded as raster XObjects
% even when a PDF is exported with ContentType="vector". Representing each
% pixel as a flat patch face keeps the slice content genuinely vector.

if nargin < 1 || isempty(ax)
    ax = gca;
end
if nargin < 2
    error("mr_compare:VectorImageDataRequired", ...
        "Image data is required.");
end
if nargin < 3 || isempty(colorLimits)
    finiteValues = double(imageData(isfinite(imageData)));
    if isempty(finiteValues)
        colorLimits = [0 1];
    else
        colorLimits = [min(finiteValues) max(finiteValues)];
        if colorLimits(1) == colorLimits(2)
            colorLimits = colorLimits(1) + [-0.5 0.5];
        end
    end
end

imageData = double(imageData);
if ~ismatrix(imageData) || isempty(imageData)
    error("mr_compare:VectorImageRequiresMatrix", ...
        "Vector slice rendering requires a nonempty 2-D matrix.");
end

[rowCount, columnCount] = size(imageData);
[rows, columns] = ndgrid(1:rowCount, 1:columnCount);
finite = isfinite(imageData(:));
rows = rows(finite);
columns = columns(finite);
faceColors = imageData(finite);
faceCount = numel(faceColors);

% A slight overlap prevents PDF viewers from showing antialiasing hairlines
% between adjacent vector faces. The overlap is only 2% of one pixel.
pixelOverlap = 0.02;
vertices = zeros(4 * faceCount, 2);
vertices(1:4:end, :) = [columns - 0.5 - pixelOverlap, rows - 0.5 - pixelOverlap];
vertices(2:4:end, :) = [columns + 0.5 + pixelOverlap, rows - 0.5 - pixelOverlap];
vertices(3:4:end, :) = [columns + 0.5 + pixelOverlap, rows + 0.5 + pixelOverlap];
vertices(4:4:end, :) = [columns - 0.5 - pixelOverlap, rows + 0.5 + pixelOverlap];
faces = reshape(1:4 * faceCount, 4, [])';

imageHandle = patch(ax, ...
    "Faces", faces, ...
    "Vertices", vertices, ...
    "FaceVertexCData", faceColors, ...
    "FaceColor", "flat", ...
    "EdgeColor", "none", ...
    "CDataMapping", "scaled", ...
    "PickableParts", "none");
set(ax, ...
    "YDir", "reverse", ...
    "XLim", [0.5 columnCount + 0.5], ...
    "YLim", [0.5 rowCount + 0.5], ...
    "CLim", double(colorLimits));
end
