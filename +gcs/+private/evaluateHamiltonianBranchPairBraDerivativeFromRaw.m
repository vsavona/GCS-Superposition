function val = evaluateHamiltonianBranchPairBraDerivativeFromRaw(H, cache, s, t, site, kind, tol)
if nargin < 7 || isempty(tol)
    tol = 1e-12;
end

oldBra = [cache.localSpinor(s, site, 1), cache.localSpinor(s, site, 2)];
switch lower(string(kind))
    case "theta"
        newBra = [cache.dThetaSpinor(s, site, 1), cache.dThetaSpinor(s, site, 2)];
    case "phi"
        newBra = [cache.dPhiSpinor(s, site, 1), cache.dPhiSpinor(s, site, 2)];
    otherwise
        error("gcs:evaluateHamiltonianBranchPairBraDerivativeFromRaw:UnknownKind", ...
            "Derivative kind must be theta or phi.");
end
ket = [cache.localSpinor(t, site, 1), cache.localSpinor(t, site, 2)];

val = 0;
alphaValues = [1, -1, 0];
for idx = 1:numel(H.oneBody.coeff)
    n = H.oneBody.site(idx);
    op = H.oneBody.op(idx);
    termVal = 0;
    for aIdx = 1:3
        alpha = alphaValues(aIdx);
        oldFactor = gcs.private.superpositionOneLocalFactor(cache, oldBra, ket, site, n, alpha);
        if abs(oldFactor) < tol
            val = fallbackDerivative(H, cache, s, t, site, kind);
            return;
        end
        newFactor = gcs.private.superpositionOneLocalFactor(cache, newBra, ket, site, n, alpha);
        termVal = termVal + cache.R(n, op, aIdx) ...
            * cache.oneRaw(s, t, n, aIdx) * (newFactor / oldFactor);
    end
    val = val + H.oneBody.coeff(idx) * termVal;
end

for idx = 1:numel(H.twoBody.coeff)
    n = H.twoBody.site1(idx);
    m = H.twoBody.site2(idx);
    op1 = H.twoBody.op1(idx);
    op2 = H.twoBody.op2(idx);
    termVal = 0;
    for aIdx = 1:3
        alpha = alphaValues(aIdx);
        for bIdx = 1:3
            beta = alphaValues(bIdx);
            oldFactor = gcs.private.superpositionTwoLocalFactor(cache, oldBra, ket, site, n, m, alpha, beta);
            if abs(oldFactor) < tol
                val = fallbackDerivative(H, cache, s, t, site, kind);
                return;
            end
            newFactor = gcs.private.superpositionTwoLocalFactor(cache, newBra, ket, site, n, m, alpha, beta);
            termVal = termVal + cache.R(n, op1, aIdx) * cache.R(m, op2, bIdx) ...
                * cache.twoRaw(s, t, n, m, aIdx, bIdx) * (newFactor / oldFactor);
        end
    end
    val = val + H.twoBody.coeff(idx) * termVal;
end
end

function val = fallbackDerivative(H, cache, s, t, site, kind)
desc = struct("site", site, "kind", kind);
val = gcs.private.evaluateHamiltonianBranchPair(H, cache, s, t, "BraDerivative", desc);
end
