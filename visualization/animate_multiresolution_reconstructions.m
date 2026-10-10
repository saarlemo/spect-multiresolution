%% Animate saved multiresolution comparison reconstructions
% Edit the settings below, then run this script.
%
% The full-FOV GIF requires results created after the fullFovSliceImages
% payload was added to run_multiresolution_comparison. Older outputs still
% create the cropped high-resolution GIF.

visualizationDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(visualizationDir);
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
setup_multiresolution_comparison();

reconstructionOutputFile = fullfile(repoRoot, ...
    "MultiResResults_NEMA_256fov_8i12s_normalized", "NEMA_results.mat");
animationOutputDir = ""; % Empty uses the output directory saved in results.config.
animationFrameRate = 1;
animationFigureSize = [1500 900];
animationRectangleLineWidth = 1.0;

reconstructionOutputFile = string(reconstructionOutputFile);
if strlength(reconstructionOutputFile) == 0
    error("Set reconstructionOutputFile at the beginning of this script.");
end
if ~isfile(reconstructionOutputFile)
    error("Reconstruction output file does not exist: %s", reconstructionOutputFile);
end

loadedOutput = load(reconstructionOutputFile);
if isfield(loadedOutput, "results")
    results = loadedOutput.results;
    if isfield(results, "config")
        cfg = results.config;
    else
        cfg = struct();
    end
    iterationVolumeFile = "";
    if isfield(results, "iterationVolumeFile")
        iterationVolumeFile = string(results.iterationVolumeFile);
    end
    if strlength(iterationVolumeFile) == 0 || ~isfile(iterationVolumeFile)
        [outputFolder, outputName] = fileparts(reconstructionOutputFile);
        if isfield(cfg, "experimentName") && strlength(string(cfg.experimentName)) > 0
            iterationVolumeFile = fullfile(outputFolder, string(cfg.experimentName) + "_highres_iterations.mat");
        else
            iterationVolumeFile = fullfile(outputFolder, regexprep(outputName, "_results$", "") + "_highres_iterations.mat");
        end
    end
    if ~isfile(iterationVolumeFile)
        error("Could not find the saved iteration-volume MAT file. Expected: %s", iterationVolumeFile);
    end
    loadedIterations = load(iterationVolumeFile, "iterationVolumes");
    iterationVolumes = loadedIterations.iterationVolumes;
elseif isfield(loadedOutput, "iterationVolumes")
    results = struct();
    cfg = struct();
    iterationVolumes = loadedOutput.iterationVolumes;
else
    error("Input file must contain either a results struct or an iterationVolumes struct.");
end

if ~isfield(cfg, "outputDir") || strlength(string(cfg.outputDir)) == 0
    cfg.outputDir = fileparts(reconstructionOutputFile);
end
if ~isfield(cfg, "experimentName") || strlength(string(cfg.experimentName)) == 0
    [~, outputName] = fileparts(reconstructionOutputFile);
    cfg.experimentName = regexprep(outputName, "_results$", "");
end
if ~isfield(cfg, "sliceDimension") || isempty(cfg.sliceDimension)
    cfg.sliceDimension = 3;
end
if ~isfield(cfg, "sliceIndex")
    cfg.sliceIndex = [];
end
if ~isfield(cfg, "sliceClim")
    cfg.sliceClim = [];
end
if ~isfield(cfg, "colormap") || strlength(string(cfg.colormap)) == 0
    cfg.colormap = "gray";
end
if ~isfield(cfg, "useLatexInterpreter")
    cfg.useLatexInterpreter = true;
end
if strlength(string(animationOutputDir)) == 0
    animationOutputDir = string(cfg.outputDir);
end
animationOutputDir = string(animationOutputDir);
if ~exist(animationOutputDir, "dir")
    mkdir(animationOutputDir);
end

methodFields = ["full_fov", "multires_1x", "multires_2x", "multires_4x", "multires_8x", "truncated"];
methodLabels = ["Full-FOV", "Multires 1x", "Multires 2x", "Multires 4x", "Multires 8x", "Truncated FOV"];
for methodIndex = 1:numel(methodFields)
    if ~isfield(iterationVolumes, methodFields(methodIndex)) ...
            || ~isfield(iterationVolumes.(methodFields(methodIndex)), "volumes") ...
            || ~isfield(iterationVolumes.(methodFields(methodIndex)), "iterations")
        error("Missing high-resolution saved iterations for '%s'.", methodFields(methodIndex));
    end
end

hasFullFovSlices = isfield(iterationVolumes, "fullFovSliceImages") ...
    && isfield(iterationVolumes.fullFovSliceImages, "iterations");
if hasFullFovSlices
    missingFullFovMethods = strings(0, 1);
    for methodIndex = 1:numel(methodFields)
        if ~isfield(iterationVolumes.fullFovSliceImages, methodFields(methodIndex))
            missingFullFovMethods(end + 1, 1) = methodFields(methodIndex); %#ok<SAGROW>
        end
    end
    if ~isempty(missingFullFovMethods)
        hasFullFovSlices = false;
        warning("mr_compare:IncompleteFullFovAnimation", ...
            "Full-FOV saved slice frames are missing for %s; only the high-resolution animation will be created.", ...
            strjoin(missingFullFovMethods, ", "));
    end
else
    warning("mr_compare:NoFullFovAnimation", ...
        "Full-FOV saved slice frames are missing; only the high-resolution animation will be created.");
end

sliceDimension = round(double(cfg.sliceDimension));
if sliceDimension < 1 || sliceDimension > 3
    error("cfg.sliceDimension must be 1, 2, or 3.");
end

highIterations = double(iterationVolumes.(methodFields(1)).iterations(:)');
for methodIndex = 2:numel(methodFields)
    highIterations = highIterations(ismember(highIterations, double(iterationVolumes.(methodFields(methodIndex)).iterations(:)')));
end
if isfield(cfg, "comparisonIterations") && ~isempty(cfg.comparisonIterations)
    highIterations = highIterations(ismember(highIterations, double(cfg.comparisonIterations(:)')));
end
if isempty(highIterations)
    error("No common saved high-resolution iterations were found across all requested methods.");
end

fullIterations = [];
if hasFullFovSlices
    fullIterations = double(iterationVolumes.fullFovSliceImages.iterations(:)');
    for methodIndex = 1:numel(methodFields)
        availableIterations = double(iterationVolumes.fullFovSliceImages.iterations( ...
            1:size(iterationVolumes.fullFovSliceImages.(methodFields(methodIndex)), 3)));
        fullIterations = fullIterations(ismember(fullIterations, availableIterations));
    end
    if isfield(cfg, "comparisonIterations") && ~isempty(cfg.comparisonIterations)
        fullIterations = fullIterations(ismember(fullIterations, double(cfg.comparisonIterations(:)')));
    end
    if isempty(fullIterations)
        hasFullFovSlices = false;
        warning("mr_compare:NoCommonFullFovFrames", ...
            "No common saved full-FOV slice iterations were found across all requested methods; only the high-resolution animation will be created.");
    end
end

firstHighVolume = iterationVolumes.(methodFields(1)).volumes(:, :, :, 1);
if isempty(cfg.sliceIndex)
    highSliceIndex = round(size(firstHighVolume, sliceDimension) / 2);
else
    highSliceIndex = round(double(cfg.sliceIndex));
end
if highSliceIndex < 1 || highSliceIndex > size(firstHighVolume, sliceDimension)
    error("cfg.sliceIndex (%d) is outside the high-resolution volume in dimension %d.", highSliceIndex, sliceDimension);
end
if sliceDimension == 1
    firstHighImage = squeeze(firstHighVolume(highSliceIndex, :, :))';
elseif sliceDimension == 2
    firstHighImage = squeeze(firstHighVolume(:, highSliceIndex, :))';
else
    firstHighImage = squeeze(firstHighVolume(:, :, highSliceIndex));
end

highValues = [];
for methodIndex = 1:numel(methodFields)
    savedIterations = double(iterationVolumes.(methodFields(methodIndex)).iterations(:)');
    volumeStack = iterationVolumes.(methodFields(methodIndex)).volumes;
    for frameIndex = 1:numel(highIterations)
        stackIndex = find(savedIterations == highIterations(frameIndex), 1, "first");
        volume = volumeStack(:, :, :, stackIndex);
        if sliceDimension == 1
            imageSlice = squeeze(volume(highSliceIndex, :, :))';
        elseif sliceDimension == 2
            imageSlice = squeeze(volume(:, highSliceIndex, :))';
        else
            imageSlice = squeeze(volume(:, :, highSliceIndex));
        end
        finiteValues = double(imageSlice(isfinite(imageSlice)));
        highValues = [highValues; finiteValues(:)]; %#ok<AGROW>
    end
end
if ~isempty(cfg.sliceClim)
    highClim = double(cfg.sliceClim);
elseif isempty(highValues)
    highClim = [0 1];
else
    highClim = prctile(highValues, [1 99.5]);
    if highClim(1) == highClim(2)
        highClim = [min(highValues) max(highValues)];
    end
    if highClim(1) == highClim(2)
        highClim = highClim(1) + [-0.5 0.5];
    end
end

if hasFullFovSlices
    fullValues = [];
    for methodIndex = 1:numel(methodFields)
        imageStack = iterationVolumes.fullFovSliceImages.(methodFields(methodIndex));
        for frameIndex = 1:numel(fullIterations)
            stackIndex = find(double(iterationVolumes.fullFovSliceImages.iterations(:)') == fullIterations(frameIndex), 1, "first");
            imageSlice = imageStack(:, :, stackIndex);
            finiteValues = double(imageSlice(isfinite(imageSlice)));
            fullValues = [fullValues; finiteValues(:)]; %#ok<AGROW>
        end
    end
    if ~isempty(cfg.sliceClim)
        fullClim = double(cfg.sliceClim);
    elseif isempty(fullValues)
        fullClim = [0 1];
    else
        fullClim = prctile(fullValues, [1 99.5]);
        if fullClim(1) == fullClim(2)
            fullClim = [min(fullValues) max(fullValues)];
        end
        if fullClim(1) == fullClim(2)
            fullClim = fullClim(1) + [-0.5 0.5];
        end
    end
end

if logical(cfg.useLatexInterpreter)
    textInterpreter = "latex";
else
    textInterpreter = "none";
end
figureBackground = [1 1 1];
textColor = [0 0 0];

highAnimationFile = fullfile(animationOutputDir, string(cfg.experimentName) + "_highres_iteration_animation.gif");
fullAnimationFile = fullfile(animationOutputDir, string(cfg.experimentName) + "_full_fov_iteration_animation.gif");
animationDelayTime = 1 / double(animationFrameRate);

fig = figure("Visible", "off", "Color", figureBackground, "Units", "pixels", ...
    "Position", [100 100 animationFigureSize(1) animationFigureSize(2)], ...
    "InvertHardcopy", "off");
layout = tiledlayout(fig, 2, 3, "Padding", "compact", "TileSpacing", "compact");
axesHandles = gobjects(1, numel(methodFields));
imageHandles = gobjects(1, numel(methodFields));
for methodIndex = 1:numel(methodFields)
    axesHandles(methodIndex) = nexttile(layout, methodIndex);
    imageHandles(methodIndex) = imagesc(axesHandles(methodIndex), zeros(size(firstHighImage)), highClim);
    axis(axesHandles(methodIndex), "image");
    axis(axesHandles(methodIndex), "off");
    set(axesHandles(methodIndex), "Color", figureBackground, "XColor", textColor, "YColor", textColor);
    title(axesHandles(methodIndex), methodLabels(methodIndex), ...
        "Interpreter", textInterpreter, "Color", textColor);
end
colormap(fig, char(string(cfg.colormap)));
titleHandle = sgtitle(layout, "", "Interpreter", textInterpreter, ...
    "Color", textColor, "FontWeight", "bold", "FontSize", 16);
for frameIndex = 1:numel(highIterations)
    for methodIndex = 1:numel(methodFields)
        savedIterations = double(iterationVolumes.(methodFields(methodIndex)).iterations(:)');
        stackIndex = find(savedIterations == highIterations(frameIndex), 1, "first");
        volume = iterationVolumes.(methodFields(methodIndex)).volumes(:, :, :, stackIndex);
        if sliceDimension == 1
            imageSlice = squeeze(volume(highSliceIndex, :, :))';
        elseif sliceDimension == 2
            imageSlice = squeeze(volume(:, highSliceIndex, :))';
        else
            imageSlice = squeeze(volume(:, :, highSliceIndex));
        end
        imageHandles(methodIndex).CData = imageSlice;
        clim(axesHandles(methodIndex), highClim);
    end
    titleHandle.String = sprintf("High-resolution volume, current iteration %d", highIterations(frameIndex));
    drawnow;
    frame = getframe(fig);
    [indexedFrame, colorMap] = rgb2ind(frame2im(frame), 256);
    if frameIndex == 1
        imwrite(indexedFrame, colorMap, highAnimationFile, "gif", ...
            "LoopCount", Inf, "DelayTime", animationDelayTime);
    else
        imwrite(indexedFrame, colorMap, highAnimationFile, "gif", ...
            "WriteMode", "append", "DelayTime", animationDelayTime);
    end
end
close(fig);

if hasFullFovSlices
    firstFullImage = iterationVolumes.fullFovSliceImages.(methodFields(1))(:, :, 1);
    fig = figure("Visible", "off", "Color", figureBackground, "Units", "pixels", ...
        "Position", [100 100 animationFigureSize(1) animationFigureSize(2)], ...
        "InvertHardcopy", "off");
    layout = tiledlayout(fig, 2, 3, "Padding", "compact", "TileSpacing", "compact");
    axesHandles = gobjects(1, numel(methodFields));
    imageHandles = gobjects(1, numel(methodFields));
    for methodIndex = 1:numel(methodFields)
        axesHandles(methodIndex) = nexttile(layout, methodIndex);
        imageHandles(methodIndex) = imagesc(axesHandles(methodIndex), zeros(size(firstFullImage)), fullClim);
        axis(axesHandles(methodIndex), "image");
        axis(axesHandles(methodIndex), "off");
        set(axesHandles(methodIndex), "Color", figureBackground, "XColor", textColor, "YColor", textColor);
        title(axesHandles(methodIndex), methodLabels(methodIndex), ...
            "Interpreter", textInterpreter, "Color", textColor);
        hold(axesHandles(methodIndex), "on");
        if isfield(iterationVolumes.fullFovSliceImages, "highResolutionRectangle") ...
                && ~isempty(iterationVolumes.fullFovSliceImages.highResolutionRectangle)
            rectangle(axesHandles(methodIndex), ...
                "Position", iterationVolumes.fullFovSliceImages.highResolutionRectangle, ...
                "EdgeColor", "r", "LineWidth", animationRectangleLineWidth);
        end
    end
    colormap(fig, char(string(cfg.colormap)));
    titleHandle = sgtitle(layout, "", "Interpreter", textInterpreter, ...
        "Color", textColor, "FontWeight", "bold", "FontSize", 16);
    for frameIndex = 1:numel(fullIterations)
        for methodIndex = 1:numel(methodFields)
            stackIndex = find(double(iterationVolumes.fullFovSliceImages.iterations(:)') == fullIterations(frameIndex), 1, "first");
            imageHandles(methodIndex).CData = iterationVolumes.fullFovSliceImages.(methodFields(methodIndex))(:, :, stackIndex);
            clim(axesHandles(methodIndex), fullClim);
        end
        titleHandle.String = sprintf("Full FOV, current iteration %d", fullIterations(frameIndex));
        drawnow;
        frame = getframe(fig);
        [indexedFrame, colorMap] = rgb2ind(frame2im(frame), 256);
        if frameIndex == 1
            imwrite(indexedFrame, colorMap, fullAnimationFile, "gif", ...
                "LoopCount", Inf, "DelayTime", animationDelayTime);
        else
            imwrite(indexedFrame, colorMap, fullAnimationFile, "gif", ...
                "WriteMode", "append", "DelayTime", animationDelayTime);
        end
    end
    close(fig);
end

fprintf("Saved high-resolution animation: %s\n", highAnimationFile);
if hasFullFovSlices
    fprintf("Saved full-FOV animation: %s\n", fullAnimationFile);
end
