function phi = superpositionBranchState(cache, branch)
phi = squeeze(cache.localSpinor(branch, :, :));
end
