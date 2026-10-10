function pzIteration = mr_compare_get_saved_multiresolution_cell(pz, savedIterations, iterationNumber)
%MR_COMPARE_GET_SAVED_MULTIRESOLUTION_CELL Extract one checkpoint from each MR cell.

if ~iscell(pz)
    error("Stored multiresolution checkpoints require a cell-array reconstruction output.");
end

pzIteration = cell(size(pz));
for ii = 1:numel(pz)
    pzIteration{ii} = mr_compare_get_saved_iteration_volume(pz{ii}, savedIterations, iterationNumber);
end
end
