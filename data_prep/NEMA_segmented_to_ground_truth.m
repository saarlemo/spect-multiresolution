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
targetVals = [ % Units kBq/mL
    0,... % Background (air)
    19.9,... % Phantom background (water)
    0,... % Spine
    0,... % 1st largest sphere
    0,... % 2nd largest sphere
    160.6,... % 3rd largest sphere
    160.6,... % 4th largest sphere
    160.6,... % 5th largest sphere
    160.6,... % 6th largest sphere
];
lut = zeros(double(max(L3D(:)))+1, 1, "like", targetVals);
lut(double(idxVals)+1) = targetVals;

ground_truth = lut(double(L3D)+1);
save(attenuationMapFile, "ground_truth", "-append")


volume3Dviewer(ground_truth, 'fit')
