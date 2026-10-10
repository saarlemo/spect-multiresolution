%% Animate differences between two saved reconstruction comparisons
% The displayed difference is reconstruction set A minus reconstruction set B.
% Both folders must contain one *_highres_iterations.mat file produced by
% run_multiresolution_comparison.

visualizationDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(visualizationDir);
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
setup_multiresolution_comparison();

reconstructionFolderA = fullfile(repoRoot, "MultiResResults_XCAT_256fov_8i12s");
reconstructionFolderB = fullfile(repoRoot, "MultiResResults_XCAT_256fov_ROSEM");
animationOutputFolder = ""; % Empty saves the GIFs in reconstructionFolderA.

sliceDimension = 3;
sliceIndex = []; % Empty selects the center of the high-resolution ROI.

roiAnimationTitle = "High-resolution ROI difference";
fullFovAnimationTitle = "Full-FOV difference";
showColorbars = true;
independentSliceColorScales = true;
changeColorScalesByIteration = false;

animationFrameRate = 3;
animationFigureSize = [1500 900];
animationFilePrefix = "reconstruction_difference";
animationColormap = "turbo";
useLatexInterpreter = true;

reconstructionFolderA = string(reconstructionFolderA);
reconstructionFolderB = string(reconstructionFolderB);
animationOutputFolder = string(animationOutputFolder);

if strlength(reconstructionFolderA) == 0 || strlength(reconstructionFolderB) == 0
    error("Set reconstructionFolderA and reconstructionFolderB at the beginning of this script.");
end
if ~isfolder(reconstructionFolderA)
    error("Reconstruction folder A does not exist: %s", reconstructionFolderA);
end
if ~isfolder(reconstructionFolderB)
    error("Reconstruction folder B does not exist: %s", reconstructionFolderB);
end
if strlength(animationOutputFolder) == 0
    animationOutputFolder = reconstructionFolderA;
end
if ~isfolder(animationOutputFolder)
    mkdir(animationOutputFolder);
end
if ~isscalar(animationFrameRate) || ~isfinite(animationFrameRate) || animationFrameRate <= 0
    error("animationFrameRate must be a positive finite scalar.");
end
if numel(animationFigureSize) ~= 2 || any(~isfinite(animationFigureSize)) ...
        || any(animationFigureSize <= 0)
    error("animationFigureSize must contain two positive finite values.");
end

filesA = dir(fullfile(reconstructionFolderA, "*_highres_iterations.mat"));
filesB = dir(fullfile(reconstructionFolderB, "*_highres_iterations.mat"));
if numel(filesA) ~= 1
    error("Expected exactly one *_highres_iterations.mat file in folder A, but found %d.", numel(filesA));
end
if numel(filesB) ~= 1
    error("Expected exactly one *_highres_iterations.mat file in folder B, but found %d.", numel(filesB));
end

fileA = fullfile(filesA(1).folder, filesA(1).name);
fileB = fullfile(filesB(1).folder, filesB(1).name);
loadedA = load(fileA, "iterationVolumes");
loadedB = load(fileB, "iterationVolumes");
if ~isfield(loadedA, "iterationVolumes") || ~isfield(loadedB, "iterationVolumes")
    error("Both iteration MAT files must contain a variable named iterationVolumes.");
end
iterationVolumesA = loadedA.iterationVolumes;
iterationVolumesB = loadedB.iterationVolumes;

requiredFields = ["full_fov", "truncated"];
for requiredIndex = 1:numel(requiredFields)
    fieldName = requiredFields(requiredIndex);
    if ~isfield(iterationVolumesA, fieldName) || ~isfield(iterationVolumesB, fieldName)
        error("Both reconstruction sets must contain the method '%s'.", fieldName);
    end
end

allFieldsA = string(fieldnames(iterationVolumesA));
allFieldsB = string(fieldnames(iterationVolumesB));
multiresFieldsA = allFieldsA(~cellfun("isempty", regexp(cellstr(allFieldsA), ...
    "^multires_[0-9]+x$", "once")));
multiresFieldsB = allFieldsB(~cellfun("isempty", regexp(cellstr(allFieldsB), ...
    "^multires_[0-9]+x$", "once")));
if ~isequal(sort(multiresFieldsA), sort(multiresFieldsB))
    error("The two reconstruction sets do not contain the same multiresolution methods.");
end
if isempty(multiresFieldsA)
    error("No multiresolution reconstruction methods were found.");
end

multiresFactors = zeros(size(multiresFieldsA));
for methodIndex = 1:numel(multiresFieldsA)
    token = regexp(multiresFieldsA(methodIndex), "^multires_([0-9]+)x$", "tokens", "once");
    multiresFactors(methodIndex) = str2double(token{1});
end
[multiresFactors, factorOrder] = sort(multiresFactors);
multiresFields = multiresFieldsA(factorOrder);
methodFields = ["full_fov", multiresFields(:)', "truncated"];
methodLabels = strings(size(methodFields));
methodLabels(1) = "Full-FOV";
for methodIndex = 1:numel(multiresFields)
    methodLabels(methodIndex + 1) = sprintf("Multires %dx", multiresFactors(methodIndex));
end
methodLabels(end) = "Truncated FOV";

sliceDimension = round(double(sliceDimension));
if ~isscalar(sliceDimension) || sliceDimension < 1 || sliceDimension > 3
    error("sliceDimension must be 1, 2, or 3.");
end

for methodIndex = 1:numel(methodFields)
    fieldName = methodFields(methodIndex);
    for dataSet = 1:2
        if dataSet == 1
            methodData = iterationVolumesA.(fieldName);
        else
            methodData = iterationVolumesB.(fieldName);
        end
        if ~isfield(methodData, "iterations") || ~isfield(methodData, "volumes")
            error("Method '%s' in reconstruction set %d lacks iterations or volumes.", fieldName, dataSet);
        end
        if size(methodData.volumes, 4) ~= numel(methodData.iterations)
            error("The saved volume and iteration counts disagree for method '%s' in set %d.", fieldName, dataSet);
        end
    end
    if ~isequal(size(iterationVolumesA.(fieldName).volumes, 1), ...
            size(iterationVolumesB.(fieldName).volumes, 1)) ...
            || ~isequal(size(iterationVolumesA.(fieldName).volumes, 2), ...
            size(iterationVolumesB.(fieldName).volumes, 2)) ...
            || ~isequal(size(iterationVolumesA.(fieldName).volumes, 3), ...
            size(iterationVolumesB.(fieldName).volumes, 3))
        error("The reconstructed volumes have different sizes for method '%s'.", fieldName);
    end
end

firstVolume = iterationVolumesA.(methodFields(1)).volumes(:, :, :, 1);
if isempty(sliceIndex)
    sliceIndex = round(size(firstVolume, sliceDimension) / 2);
else
    sliceIndex = round(double(sliceIndex));
end
if ~isscalar(sliceIndex) || sliceIndex < 1 || sliceIndex > size(firstVolume, sliceDimension)
    error("sliceIndex (%d) is outside the high-resolution ROI in dimension %d.", ...
        sliceIndex, sliceDimension);
end
if sliceDimension == 1
    firstRoiImage = squeeze(firstVolume(sliceIndex, :, :))';
elseif sliceDimension == 2
    firstRoiImage = squeeze(firstVolume(:, sliceIndex, :))';
else
    firstRoiImage = squeeze(firstVolume(:, :, sliceIndex));
end

roiIterations = double(iterationVolumesA.(methodFields(1)).iterations(:)');
for methodIndex = 1:numel(methodFields)
    roiIterations = intersect(roiIterations, ...
        double(iterationVolumesA.(methodFields(methodIndex)).iterations(:)'), "stable");
    roiIterations = intersect(roiIterations, ...
        double(iterationVolumesB.(methodFields(methodIndex)).iterations(:)'), "stable");
end
if isempty(roiIterations)
    error("No common saved iterations were found across the methods and reconstruction sets.");
end

if ~isfield(iterationVolumesA, "fullFovSliceImages") ...
        || ~isfield(iterationVolumesB, "fullFovSliceImages")
    error("Both reconstruction sets must contain saved fullFovSliceImages.");
end
fullSlicesA = iterationVolumesA.fullFovSliceImages;
fullSlicesB = iterationVolumesB.fullFovSliceImages;
if ~isfield(fullSlicesA, "iterations") || ~isfield(fullSlicesB, "iterations")
    error("Both fullFovSliceImages structs must contain their saved iterations.");
end
if ~isfield(fullSlicesA, "sliceDimension") || ~isfield(fullSlicesB, "sliceDimension") ...
        || double(fullSlicesA.sliceDimension) ~= sliceDimension ...
        || double(fullSlicesB.sliceDimension) ~= sliceDimension
    error("The saved full-FOV slices do not use sliceDimension %d.", sliceDimension);
end
if ~isfield(fullSlicesA, "highResolutionSliceIndex") ...
        || ~isfield(fullSlicesB, "highResolutionSliceIndex") ...
        || double(fullSlicesA.highResolutionSliceIndex) ~= sliceIndex ...
        || double(fullSlicesB.highResolutionSliceIndex) ~= sliceIndex
    error(["The saved full-FOV slices do not correspond to high-resolution slice %d. " ...
        "The full-FOV slice must have been saved at the slice selected in this script."], sliceIndex);
end

fullIterations = intersect(double(fullSlicesA.iterations(:)'), ...
    double(fullSlicesB.iterations(:)'), "stable");
fullIterations = intersect(fullIterations, roiIterations, "stable");
for methodIndex = 1:numel(methodFields)
    fieldName = methodFields(methodIndex);
    if ~isfield(fullSlicesA, fieldName) || ~isfield(fullSlicesB, fieldName)
        error("Saved full-FOV slices are missing for method '%s'.", fieldName);
    end
    if ~isequal(size(fullSlicesA.(fieldName), 1), size(fullSlicesB.(fieldName), 1)) ...
            || ~isequal(size(fullSlicesA.(fieldName), 2), size(fullSlicesB.(fieldName), 2))
        error("The saved full-FOV slices have different sizes for method '%s'.", fieldName);
    end
    if size(fullSlicesA.(fieldName), 3) ~= numel(fullSlicesA.iterations) ...
            || size(fullSlicesB.(fieldName), 3) ~= numel(fullSlicesB.iterations)
        error("The saved full-FOV image and iteration counts disagree for method '%s'.", fieldName);
    end
end
if isempty(fullIterations)
    error("No common saved full-FOV slice iterations were found.");
end

roiMaximumAbsoluteDifference = zeros(numel(methodFields), numel(roiIterations));
for methodIndex = 1:numel(methodFields)
    fieldName = methodFields(methodIndex);
    iterationsA = double(iterationVolumesA.(fieldName).iterations(:)');
    iterationsB = double(iterationVolumesB.(fieldName).iterations(:)');
    for frameIndex = 1:numel(roiIterations)
        indexA = find(iterationsA == roiIterations(frameIndex), 1, "first");
        indexB = find(iterationsB == roiIterations(frameIndex), 1, "first");
        volumeDifference = double(iterationVolumesA.(fieldName).volumes(:, :, :, indexA)) ...
            - double(iterationVolumesB.(fieldName).volumes(:, :, :, indexB));
        if sliceDimension == 1
            imageDifference = squeeze(volumeDifference(sliceIndex, :, :))';
        elseif sliceDimension == 2
            imageDifference = squeeze(volumeDifference(:, sliceIndex, :))';
        else
            imageDifference = squeeze(volumeDifference(:, :, sliceIndex));
        end
        finiteValues = abs(imageDifference(isfinite(imageDifference)));
        if ~isempty(finiteValues)
            roiMaximumAbsoluteDifference(methodIndex, frameIndex) = max(finiteValues);
        end
    end
end
if logical(independentSliceColorScales)
    if ~logical(changeColorScalesByIteration)
        roiColorLimitMagnitudes = repmat(max(roiMaximumAbsoluteDifference, [], 2), ...
            1, numel(roiIterations));
    else
        roiColorLimitMagnitudes = roiMaximumAbsoluteDifference;
    end
elseif logical(changeColorScalesByIteration)
    roiColorLimitMagnitudes = repmat(max(roiMaximumAbsoluteDifference, [], 1), ...
        numel(methodFields), 1);
else
    roiColorLimitMagnitudes = repmat(max(roiMaximumAbsoluteDifference, [], "all"), ...
        numel(methodFields), numel(roiIterations));
end
roiColorLimitMagnitudes(~isfinite(roiColorLimitMagnitudes) ...
    | roiColorLimitMagnitudes <= 0) = 1;

fullMaximumAbsoluteDifference = zeros(numel(methodFields), numel(fullIterations));
for methodIndex = 1:numel(methodFields)
    fieldName = methodFields(methodIndex);
    for frameIndex = 1:numel(fullIterations)
        indexA = find(double(fullSlicesA.iterations(:)') == fullIterations(frameIndex), 1, "first");
        indexB = find(double(fullSlicesB.iterations(:)') == fullIterations(frameIndex), 1, "first");
        imageDifference = double(fullSlicesA.(fieldName)(:, :, indexA)) ...
            - double(fullSlicesB.(fieldName)(:, :, indexB));
        finiteValues = abs(imageDifference(isfinite(imageDifference)));
        if ~isempty(finiteValues)
            fullMaximumAbsoluteDifference(methodIndex, frameIndex) = max(finiteValues);
        end
    end
end
if logical(independentSliceColorScales)
    if ~logical(changeColorScalesByIteration)
        fullColorLimitMagnitudes = repmat(max(fullMaximumAbsoluteDifference, [], 2), ...
            1, numel(fullIterations));
    else
        fullColorLimitMagnitudes = fullMaximumAbsoluteDifference;
    end
elseif logical(changeColorScalesByIteration)
    fullColorLimitMagnitudes = repmat(max(fullMaximumAbsoluteDifference, [], 1), ...
        numel(methodFields), 1);
else
    fullColorLimitMagnitudes = repmat(max(fullMaximumAbsoluteDifference, [], "all"), ...
        numel(methodFields), numel(fullIterations));
end
fullColorLimitMagnitudes(~isfinite(fullColorLimitMagnitudes) ...
    | fullColorLimitMagnitudes <= 0) = 1;

if logical(useLatexInterpreter)
    textInterpreter = "latex";
else
    textInterpreter = "none";
end
figureBackground = [1 1 1];
textColor = [0 0 0];
numberOfColumns = min(3, numel(methodFields));
numberOfRows = ceil(numel(methodFields) / numberOfColumns);
animationDelayTime = 1 / double(animationFrameRate);
roiAnimationFile = fullfile(animationOutputFolder, animationFilePrefix + "_roi.gif");
fullFovAnimationFile = fullfile(animationOutputFolder, animationFilePrefix + "_full_fov.gif");

fig = figure("Visible", "off", "Color", figureBackground, "Units", "pixels", ...
    "Position", [100 100 animationFigureSize(1) animationFigureSize(2)], ...
    "InvertHardcopy", "off");
layout = tiledlayout(fig, numberOfRows, numberOfColumns, ...
    "Padding", "compact", "TileSpacing", "compact");
axesHandles = gobjects(1, numel(methodFields));
imageHandles = gobjects(1, numel(methodFields));
for methodIndex = 1:numel(methodFields)
    axesHandles(methodIndex) = nexttile(layout, methodIndex);
    colorLimits = roiColorLimitMagnitudes(methodIndex, 1) * [-1 1];
    imageHandles(methodIndex) = imagesc(axesHandles(methodIndex), ...
        zeros(size(firstRoiImage)), colorLimits);
    axis(axesHandles(methodIndex), "image");
    axis(axesHandles(methodIndex), "off");
    set(axesHandles(methodIndex), "Color", figureBackground, ...
        "XColor", textColor, "YColor", textColor);
    title(axesHandles(methodIndex), methodLabels(methodIndex), ...
        "Interpreter", textInterpreter, "Color", textColor);
    if logical(showColorbars)
        colorbar(axesHandles(methodIndex), "Color", textColor);
    end
end
colormap(fig, char(animationColormap));
titleHandle = sgtitle(layout, "", "Interpreter", textInterpreter, ...
    "Color", textColor, "FontWeight", "bold", "FontSize", 16);
for frameIndex = 1:numel(roiIterations)
    for methodIndex = 1:numel(methodFields)
        fieldName = methodFields(methodIndex);
        iterationsA = double(iterationVolumesA.(fieldName).iterations(:)');
        iterationsB = double(iterationVolumesB.(fieldName).iterations(:)');
        indexA = find(iterationsA == roiIterations(frameIndex), 1, "first");
        indexB = find(iterationsB == roiIterations(frameIndex), 1, "first");
        volumeDifference = double(iterationVolumesA.(fieldName).volumes(:, :, :, indexA)) ...
            - double(iterationVolumesB.(fieldName).volumes(:, :, :, indexB));
        if sliceDimension == 1
            imageDifference = squeeze(volumeDifference(sliceIndex, :, :))';
        elseif sliceDimension == 2
            imageDifference = squeeze(volumeDifference(:, sliceIndex, :))';
        else
            imageDifference = squeeze(volumeDifference(:, :, sliceIndex));
        end
        imageHandles(methodIndex).CData = imageDifference;
        colorLimits = roiColorLimitMagnitudes(methodIndex, frameIndex) * [-1 1];
        clim(axesHandles(methodIndex), colorLimits);
    end
    titleHandle.String = sprintf("%s, iteration %d", roiAnimationTitle, roiIterations(frameIndex));
    drawnow;
    frame = getframe(fig);
    [indexedFrame, colorMap] = rgb2ind(frame2im(frame), 256);
    if frameIndex == 1
        imwrite(indexedFrame, colorMap, roiAnimationFile, "gif", ...
            "LoopCount", Inf, "DelayTime", animationDelayTime);
    else
        imwrite(indexedFrame, colorMap, roiAnimationFile, "gif", ...
            "WriteMode", "append", "DelayTime", animationDelayTime);
    end
end
close(fig);

firstFullImage = fullSlicesA.(methodFields(1))(:, :, 1);
fig = figure("Visible", "off", "Color", figureBackground, "Units", "pixels", ...
    "Position", [100 100 animationFigureSize(1) animationFigureSize(2)], ...
    "InvertHardcopy", "off");
layout = tiledlayout(fig, numberOfRows, numberOfColumns, ...
    "Padding", "compact", "TileSpacing", "compact");
axesHandles = gobjects(1, numel(methodFields));
imageHandles = gobjects(1, numel(methodFields));
for methodIndex = 1:numel(methodFields)
    axesHandles(methodIndex) = nexttile(layout, methodIndex);
    colorLimits = fullColorLimitMagnitudes(methodIndex, 1) * [-1 1];
    imageHandles(methodIndex) = imagesc(axesHandles(methodIndex), ...
        zeros(size(firstFullImage)), colorLimits);
    axis(axesHandles(methodIndex), "image");
    axis(axesHandles(methodIndex), "off");
    set(axesHandles(methodIndex), "Color", figureBackground, ...
        "XColor", textColor, "YColor", textColor);
    title(axesHandles(methodIndex), methodLabels(methodIndex), ...
        "Interpreter", textInterpreter, "Color", textColor);
    if logical(showColorbars)
        colorbar(axesHandles(methodIndex), "Color", textColor);
    end
end
colormap(fig, char(animationColormap));
titleHandle = sgtitle(layout, "", "Interpreter", textInterpreter, ...
    "Color", textColor, "FontWeight", "bold", "FontSize", 16);
for frameIndex = 1:numel(fullIterations)
    indexA = find(double(fullSlicesA.iterations(:)') == fullIterations(frameIndex), 1, "first");
    indexB = find(double(fullSlicesB.iterations(:)') == fullIterations(frameIndex), 1, "first");
    for methodIndex = 1:numel(methodFields)
        fieldName = methodFields(methodIndex);
        imageDifference = double(fullSlicesA.(fieldName)(:, :, indexA)) ...
            - double(fullSlicesB.(fieldName)(:, :, indexB));
        imageHandles(methodIndex).CData = imageDifference;
        colorLimits = fullColorLimitMagnitudes(methodIndex, frameIndex) * [-1 1];
        clim(axesHandles(methodIndex), colorLimits);
    end
    titleHandle.String = sprintf("%s, iteration %d", ...
        fullFovAnimationTitle, fullIterations(frameIndex));
    drawnow;
    frame = getframe(fig);
    [indexedFrame, colorMap] = rgb2ind(frame2im(frame), 256);
    if frameIndex == 1
        imwrite(indexedFrame, colorMap, fullFovAnimationFile, "gif", ...
            "LoopCount", Inf, "DelayTime", animationDelayTime);
    else
        imwrite(indexedFrame, colorMap, fullFovAnimationFile, "gif", ...
            "WriteMode", "append", "DelayTime", animationDelayTime);
    end
end
close(fig);

fprintf("Difference convention: reconstruction set A minus reconstruction set B.\n");
fprintf("Saved high-resolution ROI animation: %s\n", roiAnimationFile);
fprintf("Saved full-FOV animation: %s\n", fullFovAnimationFile);
