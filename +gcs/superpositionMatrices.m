function [Hmat, S, cache] = superpositionMatrices(params, H, opts)
%GCS.SUPERPOSITIONMATRICES Branch Gram and Hamiltonian matrices.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(struct("Cache", [], "UseHermiticity", true, ...
    "useParallel", false), opts);

if isempty(opts.Cache)
    cache = gcs.private.precomputeSuperpositionCore(params);
else
    cache = opts.Cache;
end
cache = gcs.private.computeSuperpositionRawTables(cache, H, struct("useParallel", opts.useParallel));

if ~isstruct(H) || ~isfield(H, "N") || H.N ~= cache.N
    error("gcs:superpositionMatrices:InvalidHamiltonian", ...
        "H must be compatible with the superposition parameters.");
end

ns = cache.ns;
S = cache.S;
Hmat = complex(zeros(ns));

if opts.UseHermiticity
    if shouldUseParallel(opts, ns)
        Hupper = complex(zeros(ns));
        parfor s = 1:ns
            row = complex(zeros(1, ns));
            for t = s:ns
                row(t) = gcs.private.evaluateHamiltonianBranchPairFromRaw(H, cache, s, t);
            end
            Hupper(s, :) = row;
        end
        Hmat = triu(Hupper) + triu(Hupper, 1)';
    else
        for s = 1:ns
            for t = s:ns
                Hmat(s, t) = gcs.private.evaluateHamiltonianBranchPairFromRaw(H, cache, s, t);
                if s ~= t
                    Hmat(t, s) = conj(Hmat(s, t));
                end
            end
        end
    end
else
    if shouldUseParallel(opts, ns)
        parfor s = 1:ns
            row = complex(zeros(1, ns));
            for t = 1:ns
                row(t) = gcs.private.evaluateHamiltonianBranchPairFromRaw(H, cache, s, t);
            end
            Hmat(s, :) = row;
        end
    else
        for s = 1:ns
            for t = 1:ns
                Hmat(s, t) = gcs.private.evaluateHamiltonianBranchPairFromRaw(H, cache, s, t);
            end
        end
    end
end

Hmat = 0.5 * (Hmat + Hmat');
S = 0.5 * (S + S');
cache.H = H;
cache.HBranch = Hmat;
cache.S = S;
end

function tf = shouldUseParallel(opts, ns)
tf = isfield(opts, "useParallel") && logical(opts.useParallel) ...
    && ns > 1 && gcs.private.isParallelAvailable();
end
