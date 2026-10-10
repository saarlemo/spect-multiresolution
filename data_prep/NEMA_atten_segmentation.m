clear;clc;
dataPrepDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(dataPrepDir);
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
setup_multiresolution_comparison();
attenuationMapFile = fullfile(repoRoot, ...
    "MultiResResults_NEMA_256fov_8i12s_normalized", "NEMA_attenuation_map.mat");

%% Load data and mask
load(attenuationMapFile);
I = alignedCtMuMap;
I_mask = imbinarize(alignedCtMuMap);

%% Remove bed and empty center from mask
se = strel('disk', 5); % Remove bed
I_mask = imopen(I_mask, se);
I_mask = imclose(I_mask, se);

se = strel('disk', 40); % Remove empty center
I_mask = imdilate(I_mask, se);
I_mask = imerode(I_mask, se);

%% Rescale image to uint8
I = I .* I_mask;
for k = 1:size(I, 3)
    Islice = I(:, :, k);
    Islice = Islice .* (255 / max(Islice(:)));
    Islice = uint8(Islice);
    I(:, :, k) = Islice;
end
I = uint8(I);


%% Segmentation
% Inputs
% I       = uint8 preprocessed volume
% I_mask  = logical mask volume

Z = size(I,3);

% Parameters
modelName = "sam2-large";

scoreThreshold = 1e-1;
pointGridSize = [48 48];

minArea = 60;           % remove tiny masks
maxAreaFrac = 1.0;     % remove huge whole-phantom masks

% Storage for per-slice SAM results
sliceMasks  = cell(Z,1);
sliceScores = cell(Z,1);
sliceAreas  = cell(Z,1);

% Loop 1: Segment each slice independently
tFullStart = tic;
for k = 1:Z
    tStart = tic;

    Islice = I(:,:,k);
    maskSlice = I_mask(:,:,k);

    if ~any(Islice(:)) || ~any(maskSlice(:))
        fprintf("Slice %d skipped: empty slice\n", k);
        continue
    end

    [masks,scores] = imsegsam(Islice, ...
        ModelName=modelName, ...
        ScoreThreshold=scoreThreshold, ...
        PointGridSize=pointGridSize, ...
        ExecutionEnvironment="auto", ...
        PointGridMask=maskSlice, ...
        PointBatchSize=64, ...
        Verbose=false);

    elapsedTime = toc(tStart);
    fprintf("Slice %d segmented in %.2f seconds\n", k, elapsedTime);

    if masks.NumObjects == 0
        continue
    end

    maxArea = maxAreaFrac * numel(Islice);

    thisMasks = {};
    thisScores = [];
    thisAreas = [];

    for m = 1:masks.NumObjects
        BW = false(masks.ImageSize);
        BW(masks.PixelIdxList{m}) = true;

        A = nnz(BW);

        % Filter tiny masks and very large masks
        if A < minArea || A > maxArea
            continue
        end

        thisMasks{end+1} = BW;
        thisScores(end+1) = scores(m);
        thisAreas(end+1) = A;
    end

    sliceMasks{k}  = thisMasks;
    sliceScores{k} = thisScores;
    sliceAreas{k}  = thisAreas;
end
elapsedTime = toc(tFullStart);
fprintf("Segmentation complete in %.2f seconds\n", elapsedTime);

%% Loop 2: Track masks through z and fill 1-slice gaps

L3D = zeros(size(I), "uint16");

% Tracking parameters
gapMax = 1;
maxGap = gapMax;

minDiceDirect = 0.30;       % match k to k-1
minDiceGap    = 0.05;       % match k to k-2; lower because shape may change
maxCentroidShift = 10;      % pixels; tune for your phantom

% Empty track template
emptyTrack = struct( ...
    "Label", uint16([]), ...
    "LastSlice", [], ...
    "Mask", [], ...
    "Centroid", [], ...
    "Area", [] ...
);

tracks = repmat(emptyTrack, 0, 1);
nextLabel = uint16(1);

% Main tracking loop
for k = 1:Z

    currMasks = sliceMasks{k};

    if isempty(currMasks)
        % Important: do not reset tracks.
        % Tracks are kept alive for one missing slice.
        continue
    end

    currAreas = sliceAreas{k};

    % Only compare to tracks that existed before this slice.
    % This avoids matching two masks from the same slice to each other.
    oldTracks = tracks;
    updatedOldTracks = oldTracks;
    usedOldTracks = false(numel(oldTracks), 1);

    newTracks = repmat(emptyTrack, 0, 1);

    % Process smaller masks first to reduce domination by large SAM masks
    [~, order] = sort(currAreas, "ascend");

    Lk = zeros(size(I,1), size(I,2), "uint16");

    for ii = 1:numel(order)

        c = order(ii);
        BW = currMasks{c};

        if ~any(BW(:))
            continue
        end

        [yy, xx] = find(BW);
        currCentroid = [mean(xx), mean(yy)];
        currArea = nnz(BW);

        bestScore = -Inf;
        bestTrack = 0;
        bestDice = 0;

        % Find best previous track
        for t = 1:numel(oldTracks)

            if usedOldTracks(t)
                continue
            end

            dz = k - oldTracks(t).LastSlice;

            % Allow direct match k-1 -> k
            % or one-gap match k-2 -> k
            if dz < 1 || dz > gapMax + 1
                continue
            end

            centroidDistance = norm(currCentroid - oldTracks(t).Centroid);

            if centroidDistance > maxCentroidShift
                continue
            end

            BWprev = oldTracks(t).Mask;

            intersectionArea = nnz(BW & BWprev);
            dice = 2 * intersectionArea / (nnz(BW) + nnz(BWprev));

            if dz == 1
                requiredDice = minDiceDirect;
            else
                requiredDice = minDiceGap;
            end

            if dice < requiredDice
                continue
            end

            % Prefer high Dice, mildly penalize centroid movement
            score = dice - 0.01 * centroidDistance;

            if score > bestScore
                bestScore = score;
                bestTrack = t;
                bestDice = dice;
            end
        end

        % Assign label
        if bestTrack > 0

            label = oldTracks(bestTrack).Label;
            dz = k - oldTracks(bestTrack).LastSlice;

            % If the object disappeared for exactly one slice,
            % fill the missing slice using interpolation.
            if dz == 2

                missingSlice = k - 1;

                BWprev = oldTracks(bestTrack).Mask;
                BWnext = BW;

                BWmid = interpolateBinaryMask(BWprev, BWnext, 0.5);

                temp = L3D(:,:,missingSlice);
                emptyPixels = temp == 0;

                temp(BWmid & emptyPixels) = label;
                L3D(:,:,missingSlice) = temp;

                fprintf("Filled 1-slice tracking gap for label %d at slice %d\n", ...
                    label, missingSlice);
            end

            usedOldTracks(bestTrack) = true;

            % Update matched track
            updatedOldTracks(bestTrack).LastSlice = k;
            updatedOldTracks(bestTrack).Mask = BW;
            updatedOldTracks(bestTrack).Centroid = currCentroid;
            updatedOldTracks(bestTrack).Area = currArea;

        else

            % New object
            label = nextLabel;
            nextLabel = nextLabel + 1;

            newTrack = emptyTrack;
            newTrack.Label = label;
            newTrack.LastSlice = k;
            newTrack.Mask = BW;
            newTrack.Centroid = currCentroid;
            newTrack.Area = currArea;

            newTracks(end+1,1) = newTrack;
        end

        % Write current slice label
        Lk(BW & Lk == 0) = label;

        fprintf("Slice %d mask %d assigned label %d, best Dice %.3f\n", ...
            k, c, label, bestDice);
    end

    L3D(:,:,k) = Lk;

    % Combine updated old tracks and new tracks
    tracks = [updatedOldTracks(:); newTracks(:)];

    % Drop tracks that have been missing too long
    keepTrack = true(numel(tracks), 1);

    for t = 1:numel(tracks)
        if k - tracks(t).LastSlice > gapMax + 1
            keepTrack(t) = false;
        end
    end

    tracks = tracks(keepTrack);
end

% Post-process: force-fill N-slice gaps in L3D
maxCentroidShiftGap = 15;   % pixels; tune
areaRatioLimit = 8;         % allow size change across the gap
forceFill = true;           % true = overwrite existing labels in interpolated region

Z = size(L3D,3);

for k0 = 1:Z-1

    Lstart = L3D(:,:,k0);
    startIDs = setdiff(unique(Lstart), 0);

    if isempty(startIDs)
        continue
    end

    for i = 1:numel(startIDs)

        idStart = startIDs(i);
        BWstart = Lstart == idStart;

        [ys, xs] = find(BWstart);
        if isempty(xs)
            continue
        end

        cStart = [mean(xs), mean(ys)];
        aStart = nnz(BWstart);

        % Try gaps of length 1, 2, ..., maxGap
        for gapLength = 1:maxGap

            k1 = k0 + gapLength + 1;

            if k1 > Z
                continue
            end

            % Require the object to be absent from all intermediate slices
            objectInGap = false;

            for kg = k0+1:k1-1
                if any(L3D(:,:,kg) == idStart, "all")
                    objectInGap = true;
                    break
                end
            end

            if objectInGap
                continue
            end

            Lend = L3D(:,:,k1);
            endIDs = setdiff(unique(Lend), 0);

            if isempty(endIDs)
                continue
            end

            bestID = 0;
            bestDist = Inf;

            for j = 1:numel(endIDs)

                idEnd = endIDs(j);
                BWend = Lend == idEnd;

                [ye, xe] = find(BWend);
                if isempty(xe)
                    continue
                end

                cEnd = [mean(xe), mean(ye)];
                aEnd = nnz(BWend);

                centroidDistance = norm(cStart - cEnd);
                areaRatio = max(aStart, aEnd) / min(aStart, aEnd);

                if centroidDistance <= maxCentroidShiftGap && ...
                   areaRatio <= areaRatioLimit && ...
                   centroidDistance < bestDist

                    bestDist = centroidDistance;
                    bestID = idEnd;
                end
            end

            if bestID == 0
                continue
            end

            BWend = Lend == bestID;

            % Fill every missing slice with interpolated masks
            for g = 1:gapLength

                kg = k0 + g;
                alpha = g / (gapLength + 1);

                BWinterp = interpolateBinaryMask(BWstart, BWend, alpha);

                Lgap = L3D(:,:,kg);

                if forceFill
                    Lgap(BWinterp) = idStart;
                    nWritten = nnz(BWinterp);
                else
                    writePixels = BWinterp & (Lgap == 0);
                    Lgap(writePixels) = idStart;
                    nWritten = nnz(writePixels);
                end

                L3D(:,:,kg) = Lgap;

                fprintf("Force-filled %d-slice gap: slice %d, label %d, alpha %.2f, wrote %d pixels\n", ...
                    gapLength, kg, idStart, alpha, nWritten);
            end

            % If the object has a different label after the gap, merge it
            if bestID ~= idStart
                L3D(L3D == bestID) = idStart;
            end

            % Once this start object has been connected to an end object,
            % stop trying larger gaps from this same k0/idStart.
            break
        end
    end
end

% Sort labels by final 3D volume

ids = setdiff(unique(L3D), 0);
volumes = zeros(numel(ids), 1);

for i = 1:numel(ids)
    volumes(i) = nnz(L3D == ids(i));
end

[~, order] = sort(volumes, "descend");

L3D_sorted = zeros(size(L3D), "uint16");

for newID = 1:numel(order)
    oldID = ids(order(newID));
    L3D_sorted(L3D == oldID) = newID;
end

L3D = L3D_sorted;

volume3Dviewer(L3D)
save(attenuationMapFile, "L3D", "-append")

%% Helper function
function BWmid = interpolateBinaryMask(BW1, BW2, alpha)
%INTERPOLATEBINARYMASK Interpolate between two binary masks.
%
% alpha = 0   returns BW1-like shape
% alpha = 1   returns BW2-like shape
% alpha = 0.5 returns halfway shape

    BW1 = logical(BW1);
    BW2 = logical(BW2);

    % Signed distance transform:
    % positive inside, negative outside
    D1 = bwdist(~BW1) - bwdist(BW1);
    D2 = bwdist(~BW2) - bwdist(BW2);

    Dmid = (1 - alpha) * D1 + alpha * D2;

    BWmid = Dmid > 0;
end
