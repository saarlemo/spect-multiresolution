clear;clc;
load('MultiResResults_NEMA_256fov/NEMA_attenuation_map.mat');

idxVals = [
    0,... % Background (air)
    1,... % Phantom background (water)
    3,... % Spine
    6,... % 1st largest sphere
    9,... % 2nd largest sphere
    8,... % 3rd largest sphere
    16,... % 4th largest sphere
    18,... % 5th largest sphere
    19,... % 6th largest sphere
];
targetVals = [ % CNR mask
    0,... % Background (air)
    2,... % Phantom background (water)
    1,... % Spine
    1,... % 1st largest sphere
    1,... % 2nd largest sphere
    1,... % 3rd largest sphere
    1,... % 4th largest sphere
    1,... % 5th largest sphere
    1,... % 6th largest sphere
];
lut = zeros(double(max(L3D(:)))+1, 1, "like", targetVals);
lut(double(idxVals)+1) = targetVals;

CNR_mask = lut(double(L3D)+1);
save("MultiResResults_NEMA_256fov/NEMA_attenuation_map.mat", "CNR_mask", "-append")

volume3Dviewer(CNR_mask, 'fit')