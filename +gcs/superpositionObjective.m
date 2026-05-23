function [F, E, cache, info] = superpositionObjective(params, H, opts)
%GCS.SUPERPOSITIONOBJECTIVE Fixed-amplitude objective with optional log-det barrier.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(struct( ...
    "BarrierKappa", 0, ...
    "GramTolerance", 1e-10, ...
    "Cache", [], ...
    "useParallel", false), opts);

[E, cache] = gcs.superpositionEnergy(params, H, struct( ...
    "Cache", opts.Cache, "useParallel", opts.useParallel));
F = E;
info = struct("logdetS", 0, "gramIsPD", true, "cholFlag", 0);

if opts.BarrierKappa ~= 0
    S = 0.5 * (cache.S + cache.S');
    [L, p] = chol(S, "lower");
    info.cholFlag = p;
    info.gramIsPD = (p == 0) && min(real(diag(L))) > opts.GramTolerance;
    if ~info.gramIsPD
        F = inf;
        return;
    end
    info.logdetS = 2 * sum(log(real(diag(L))));
    F = E - opts.BarrierKappa * info.logdetS;
end
end
