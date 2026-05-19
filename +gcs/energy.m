function [E, cache] = energy(params, H, opts)
%GCS.ENERGY Variational energy using product-state primitives only.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(gcs.private.defaultEnergyOptions(), opts);

gcs.private.assertValidParams(params);
if ~isstruct(H) || ~isfield(H, "N") || H.N ~= numel(params.x)
    error("gcs:energy:InvalidHamiltonian", ...
        "H must be a Hamiltonian struct compatible with params.");
end

if ~isempty(opts.Cache)
    cache = opts.Cache;
else
    cache = gcs.private.precomputeCore(params);
end

cache = gcs.private.computeRawTables(cache, opts);
[E, termCache] = gcs.private.evaluateHamiltonianFromCache(H, cache);
E = real(E);

cache.H = H;
cache.energy = E;
cache.termCache = termCache;
cache.options = opts;
end
