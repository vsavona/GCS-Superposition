function table = superpositionOverlapAllBraZPairs(cache, braBranch, ketBranch, tol)
%SUPERPOSITIONOVERLAPALLBRAZPAIRS All <phi_s|Z_p Z_q|phi_t> overlaps.

if nargin < 4 || isempty(tol)
    tol = 1e-12;
end

N = cache.N;
local = reshape(cache.localS(braBranch, ketBranch, :), [], 1);
braUp = reshape(cache.localSpinor(braBranch, :, 1), [], 1);
braDown = reshape(cache.localSpinor(braBranch, :, 2), [], 1);
ketUp = reshape(cache.localSpinor(ketBranch, :, 1), [], 1);
ketDown = reshape(cache.localSpinor(ketBranch, :, 2), [], 1);
zLocal = conj(braUp) .* ketUp - conj(braDown) .* ketDown;

if any(abs(local) < tol)
    table = scalarFallback(cache, braBranch, ketBranch);
    return;
end

ratio = zLocal ./ local;
table = cache.S(braBranch, ketBranch) * (ratio * ratio.');
table(1:N+1:end) = cache.S(braBranch, ketBranch);
end

function table = scalarFallback(cache, braBranch, ketBranch)
N = cache.N;
table = complex(zeros(N));
for p = 1:N
    for q = p+1:N
        val = gcs.private.superpositionOverlap(cache, braBranch, ketBranch, "BraZSites", [p, q]);
        table(p, q) = val;
        table(q, p) = val;
    end
end
table(1:N+1:end) = cache.S(braBranch, ketBranch);
end
