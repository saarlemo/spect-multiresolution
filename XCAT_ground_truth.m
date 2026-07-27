clear;clc

f = fopen('/home/niilo/Documents/tomodata/GATE/XCAT/xcat_350MBq_v2/output_heart_SPECT_192px_act_1.bin');
ground_truth = fread(f, 'float32');
fclose(f);
ground_truth = reshape(ground_truth, 256, 256, 192);
ground_truth = flipud(ground_truth);
ground_truth = rot90(ground_truth);
ground_truth = flip(ground_truth, 3);
axialShift = 0;
ground_truth = padarray(ground_truth, [0 0 64+axialShift], 0, "pre");
ground_truth = padarray(ground_truth, [0 0 64-axialShift], 0, "post");
ground_truth = ground_truth(:, :, floor((size(ground_truth,3)-256)/2) + (1:256));


CNR_mask = ground_truth;
CNR_mask((CNR_mask > 0) & (CNR_mask ~= 75)) = 2;
CNR_mask(CNR_mask == 75) = 1;

% Replace the relative values with the physical kBq/mL conversion here.
% The former arbitrary "* 15" test scaling was intentionally removed.
relativeToKbqPerMl = NaN;
if ~isfinite(relativeToKbqPerMl) || relativeToKbqPerMl <= 0
    error("mr_compare:XcatGroundTruthUnits", ...
        "Set relativeToKbqPerMl before saving ground_truth.");
end
ground_truth = ground_truth * relativeToKbqPerMl;

save("MultiResResults_XCAT_256fov/XCAT_attenuation_map.mat", "ground_truth", "CNR_mask", '-append')
% volume3Dviewer(CNR_mask)
