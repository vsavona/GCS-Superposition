function [E, cache] = superpositionEnergy(params, H, opts)
%GCS.SUPERPOSITIONENERGY Rayleigh quotient for the superposition GCS ansatz.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(struct("Cache", [], "UseHermiticity", true, ...
    "useParallel", false), opts);

if isempty(opts.Cache) || ~isfield(opts.Cache, "HBranch")
    [Hmat, S, cache] = gcs.superpositionMatrices(params, H, opts);
else
    cache = opts.Cache;
    Hmat = cache.HBranch;
    S = cache.S;
end

c = cache.params.c(:);
normVal = real(c' * S * c);
if normVal <= 0 || ~isfinite(normVal)
    error("gcs:superpositionEnergy:NonPositiveNorm", ...
        "The branch Gram norm c'*S*c must be positive.");
end

E = real(c' * Hmat * c) / normVal;
cache.energy = E;
cache.norm = normVal;
cache.rayleighNumerator = c' * Hmat * c;
end
