function [pz, recPar, opt, fp] = mr_compare_reconstruct(options)
%MR_COMPARE_RECONSTRUCT Use the same OSEM projection subsets for every model.

initialRng = rng;
restoreRng = onCleanup(@() rng(initialRng)); %#ok<NASGU>
rng(67, "twister");
if exist("reconstructions_mainSPECT", "file") == 2
    [pz, recPar, opt, fp] = reconstructions_mainSPECT(options);
else
    [pz, recPar, opt, fp] = reconstructions_main(options);
end
end
