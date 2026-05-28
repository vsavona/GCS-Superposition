function [Hmat, S, cache] = superpositionMatrices(params, H, opts)
%GCS.SUPERPOSITIONMATRICES Branch Gram and Hamiltonian matrices.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(struct("Cache", [], "UseHermiticity", true), opts);

if isempty(opts.Cache)
    cache = gcs.private.precomputeSuperpositionCore(params);
else
    cache = opts.Cache;
end
cache = gcs.private.computeSuperpositionRawTables(cache, H);

if ~isstruct(H) || ~isfield(H, "N") || H.N ~= cache.N
    error("gcs:superpositionMatrices:InvalidHamiltonian", ...
        "H must be compatible with the superposition parameters.");
end

ns = cache.ns;
S = cache.S;
Hmat = complex(zeros(ns));

if opts.UseHermiticity
    for s = 1:ns
        for t = s:ns
            Hmat(s, t) = gcs.private.evaluateHamiltonianBranchPairFromRaw(H, cache, s, t);
            if s ~= t
                Hmat(t, s) = conj(Hmat(s, t));
            end
        end
    end
else
    for s = 1:ns
        for t = 1:ns
            Hmat(s, t) = gcs.private.evaluateHamiltonianBranchPairFromRaw(H, cache, s, t);
        end
    end
end

Hmat = 0.5 * (Hmat + Hmat');
S = 0.5 * (S + S');
cache.H = H;
cache.HBranch = Hmat;
cache.S = S;
end
