function values = superpositionOverlapAllBraDerivatives(cache, braBranch, ketBranch, kind, tol)
%SUPERPOSITIONOVERLAPALLBRADERIVATIVES All <d_k phi_s|phi_t> overlaps.

if nargin < 5 || isempty(tol)
    tol = 1e-12;
end

N = cache.N;
local = reshape(cache.localS(braBranch, ketBranch, :), [], 1);
ketUp = reshape(cache.localSpinor(ketBranch, :, 1), [], 1);
ketDown = reshape(cache.localSpinor(ketBranch, :, 2), [], 1);
switch lower(string(kind))
    case "theta"
        dUp = reshape(cache.dThetaSpinor(braBranch, :, 1), [], 1);
        dDown = reshape(cache.dThetaSpinor(braBranch, :, 2), [], 1);
    case "phi"
        dUp = reshape(cache.dPhiSpinor(braBranch, :, 1), [], 1);
        dDown = reshape(cache.dPhiSpinor(braBranch, :, 2), [], 1);
    otherwise
        error("gcs:superpositionOverlapAllBraDerivatives:UnknownKind", ...
            "Derivative kind must be theta or phi.");
end

dLocal = conj(dUp) .* ketUp + conj(dDown) .* ketDown;
if any(abs(local) < tol)
    values = scalarFallback(cache, braBranch, ketBranch, kind);
    return;
end

values = (cache.S(braBranch, ketBranch) * (dLocal ./ local)).';
end

function values = scalarFallback(cache, braBranch, ketBranch, kind)
N = cache.N;
values = complex(zeros(1, N));
for site = 1:N
    desc = struct("site", site, "kind", kind);
    values(site) = gcs.private.superpositionOverlap(cache, braBranch, ketBranch, ...
        "BraDerivative", desc);
end
end
