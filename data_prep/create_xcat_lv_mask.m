function report = create_xcat_lv_mask(referenceFile, baselineFile, labeledFile, outputFile, axialShift)
%CREATE_XCAT_LV_MASK Build an LV wall/cavity mask from two XCAT generations.
%
% The baseline and labeled files are 256-by-256-by-192 float32 activity
% phantoms generated with identical anatomy. In the labeled phantom, set
% myoLV_act to 175 and bldplLV_act to 202; leave other activities unchanged.
% axialShift is the independently verified alignment in reference voxels.
% Labels: 0 outside, 1 LV wall, 2 other tissue, 3 LV cavity, 4 other myocardium.

arguments
    referenceFile (1,1) string
    baselineFile (1,1) string
    labeledFile (1,1) string
    outputFile (1,1) string
    axialShift (1,1) double {mustBeInteger}
end
if isfile(outputFile)
    error("mr_compare:MaskOutputExists", "Refusing to overwrite %s.", outputFile);
end
baseline = read_xcat_activity(baselineFile, axialShift);
labeled = read_xcat_activity(labeledFile, axialShift);
data = load(referenceFile, "ground_truth", "CNR_mask", "grid");
if ~isfield(data, "ground_truth") || ~isfield(data, "CNR_mask") || ~isfield(data, "grid") || ...
        ~isequal(size(data.CNR_mask), size(baseline))
    error("mr_compare:XcatReferenceMask", "Reference must contain a same-sized CNR_mask and grid.");
end
existing = data.CNR_mask;
if any(~ismember(unique(existing(:)), [0 1 2]))
    error("mr_compare:XcatReferenceMask", "The reference must have the original 0/1/2 XCAT mask labels.");
end
myocardium = existing == 1;
wall = baseline == 75 & labeled == 175;
cavity = baseline == 2 & labeled == 202;
if ~any(wall(:)) || ~any(cavity(:)) || ...
        ~isequal(baseline == 75, myocardium) || ...
        any(wall(:) & ~myocardium(:)) || any(cavity(:) & existing(:) ~= 2) || ...
        nnz(baseline ~= labeled) ~= nnz(wall | cavity)
    error("mr_compare:XcatLabelMismatch", ...
        "Generated LV labels do not align with the reference myocardium and tissue mask.");
end
activityScale = double(median(data.ground_truth(wall))) / 75;
if ~isfinite(activityScale) || activityScale <= 0 || ...
        any(abs(double(data.ground_truth(wall)) - 75 * activityScale) > 1e-4) || ...
        any(abs(double(data.ground_truth(cavity)) - 2 * activityScale) > 1e-4)
    error("mr_compare:XcatLabelMismatch", ...
        "Generated LV wall and cavity do not match the reference activity values.");
end
CNR_mask = uint8(existing);
CNR_mask(myocardium) = 4;
CNR_mask(wall) = 1;
CNR_mask(cavity) = 3;
grid = data.grid;
report = struct("referenceFile", referenceFile, "baselineFile", baselineFile, ...
    "labeledFile", labeledFile, "axialShift", axialShift, "activityScale", activityScale, ...
    "wallVoxels", nnz(wall), "cavityVoxels", nnz(cavity), ...
    "otherMyocardiumVoxels", nnz(CNR_mask == 4), ...
    "backgroundVoxels", nnz(CNR_mask == 2));
save(outputFile, "CNR_mask", "grid", "report", "-v7.3");
end

function volume = read_xcat_activity(fileName, axialShift)
fid = fopen(fileName, "r");
if fid < 0, error("mr_compare:XcatSource", "Cannot open %s.", fileName); end
cleanup = onCleanup(@() fclose(fid));
volume = fread(fid, 256 * 256 * 192 + 1, "single=>single");
if numel(volume) ~= 256 * 256 * 192
    error("mr_compare:XcatSourceSize", "Expected a 256-by-256-by-192 float32 volume in %s.", fileName);
end
volume = reshape(volume, 256, 256, 192);
volume = flip(rot90(flipud(volume)), 3);
volume = padarray(volume, [0 0 32], 0, "both");
if abs(axialShift) >= size(volume,3)
    error("mr_compare:XcatAxialShift", "Axial shift exceeds the volume size.");
end
volume = circshift(volume, [0 0 axialShift]);
if axialShift > 0
    volume(:,:,1:axialShift) = 0;
elseif axialShift < 0
    volume(:,:,end+axialShift+1:end) = 0;
end
end
