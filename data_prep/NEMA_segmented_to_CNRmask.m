clear;clc;
dataPrepDir = fileparts(mfilename("fullpath"));
suiteDir = fileparts(dataPrepDir);
repoRoot = fileparts(suiteDir);
addpath(suiteDir);
setup_multiresolution_comparison();
attenuationMapFile = fullfile(repoRoot, ...
    "MultiResResults_NEMA_256fov_8i12s_normalized", "NEMA_attenuation_map.mat");
load(attenuationMapFile);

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
targetVals = [ % CNR mask: 1=hot sphere, 2=phantom background, 3=cold sphere, 4=spine
    0,... % Background (air)
    2,... % Phantom background (water)
    4,... % Spine
    3,... % 1st largest sphere (cold)
    3,... % 2nd largest sphere (cold)
    1,... % 3rd largest sphere
    1,... % 4th largest sphere
    1,... % 5th largest sphere
    1,... % 6th largest sphere
];
lut = zeros(double(max(L3D(:)))+1, 1, "like", targetVals);
lut(double(idxVals)+1) = targetVals;

CNR_mask = lut(double(L3D)+1);
save(attenuationMapFile, "CNR_mask", "-append")

volume3Dviewer(CNR_mask, 'fit')
