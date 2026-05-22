function phi = superpositionDerivativeState(cache, branch, site, kind)
phi = gcs.private.superpositionBranchState(cache, branch);
switch lower(string(kind))
    case "theta"
        phi(site, :) = squeeze(cache.dThetaSpinor(branch, site, :)).';
    case "phi"
        phi(site, :) = squeeze(cache.dPhiSpinor(branch, site, :)).';
    otherwise
        error("gcs:superpositionDerivativeState:UnknownKind", ...
            "Derivative kind must be theta or phi.");
end
end
