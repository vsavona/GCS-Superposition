function values = evaluateHamiltonianBranchPairAllBraDerivativesFromRaw(H, cache, s, t, kind, tol)
%EVALUATEHAMILTONIANBRANCHPAIRALLBRADERIVATIVESFROMRAW Batched branch derivatives.
%   values(k) is the branch-pair Hamiltonian matrix element with the bra
%   spinor on site k replaced by d_kind phi_{s,k}.

if nargin < 6 || isempty(tol)
    tol = 1e-12;
end

N = cache.N;
values = complex(zeros(1, N));

braUp = reshape(cache.localSpinor(s, :, 1), [], 1);
braDown = reshape(cache.localSpinor(s, :, 2), [], 1);
ketUp = reshape(cache.localSpinor(t, :, 1), [], 1);
ketDown = reshape(cache.localSpinor(t, :, 2), [], 1);
switch lower(string(kind))
    case "theta"
        dUp = reshape(cache.dThetaSpinor(s, :, 1), [], 1);
        dDown = reshape(cache.dThetaSpinor(s, :, 2), [], 1);
    case "phi"
        dUp = reshape(cache.dPhiSpinor(s, :, 1), [], 1);
        dDown = reshape(cache.dPhiSpinor(s, :, 2), [], 1);
    otherwise
        error("gcs:evaluateHamiltonianBranchPairAllBraDerivativesFromRaw:UnknownKind", ...
            "Derivative kind must be theta or phi.");
end

A = conj(braUp) .* ketUp;
B = conj(braDown) .* ketDown;
P = conj(braUp) .* ketDown;
Q = conj(braDown) .* ketUp;
overlap = A + B;
z = A - B;

Ad = conj(dUp) .* ketUp;
Bd = conj(dDown) .* ketDown;
Pd = conj(dUp) .* ketDown;
Qd = conj(dDown) .* ketUp;
dOverlap = Ad + Bd;
dZ = Ad - Bd;

onesVec = ones(N, 1);
alphaValues = [1, -1, 0];

for idx = 1:numel(H.oneBody.coeff)
    n = H.oneBody.site(idx);
    op = H.oneBody.op(idx);
    coeff = H.oneBody.coeff(idx);
    for aIdx = 1:3
        raw = cache.oneRaw(s, t, n, aIdx);
        prefactor = coeff * cache.R(n, op, aIdx) * raw;
        if prefactor == 0
            continue;
        end

        alpha = alphaValues(aIdx);
        switch alpha
            case 1
                oldLocal = A .* cache.phaseHalfPlus(:, n) + B .* cache.phaseHalfMinus(:, n);
                newLocal = Ad .* cache.phaseHalfPlus(:, n) + Bd .* cache.phaseHalfMinus(:, n);
                oldLocal(n) = P(n);
                newLocal(n) = Pd(n);
            case -1
                oldLocal = A .* cache.phaseHalfMinus(:, n) + B .* cache.phaseHalfPlus(:, n);
                newLocal = Ad .* cache.phaseHalfMinus(:, n) + Bd .* cache.phaseHalfPlus(:, n);
                oldLocal(n) = Q(n);
                newLocal(n) = Qd(n);
            otherwise
                oldLocal = overlap;
                newLocal = dOverlap;
                oldLocal(n) = z(n);
                newLocal(n) = dZ(n);
        end
        [values, usedFallback] = addReplacementVector(values, prefactor, oldLocal, newLocal, H, cache, s, t, kind, tol);
        if usedFallback
            return;
        end
    end
end

for idx = 1:numel(H.twoBody.coeff)
    n = H.twoBody.site1(idx);
    m = H.twoBody.site2(idx);
    op1 = H.twoBody.op1(idx);
    op2 = H.twoBody.op2(idx);
    coeff = H.twoBody.coeff(idx);
    tPhase = cache.params.M(n, m) / 2;

    for aIdx = 1:3
        alpha = alphaValues(aIdx);
        phaseAlphaAtM = exp(1i * alpha * tPhase);
        phaseAlpha = phaseColumn(cache, aIdx, n, onesVec);
        for bIdx = 1:3
            beta = alphaValues(bIdx);
            raw = cache.twoRaw(s, t, n, m, aIdx, bIdx);
            prefactor = coeff * cache.R(n, op1, aIdx) * cache.R(m, op2, bIdx) * raw;
            if prefactor == 0
                continue;
            end

            phaseBeta = phaseColumn(cache, bIdx, m, onesVec);
            phasePair = phaseAlpha .* phaseBeta;
            oldLocal = A .* phasePair + B .* conj(phasePair);
            newLocal = Ad .* phasePair + Bd .* conj(phasePair);

            phaseBetaAtN = exp(1i * beta * tPhase);
            switch alpha
                case 1
                    oldLocal(n) = P(n) * conj(phaseBetaAtN);
                    newLocal(n) = Pd(n) * conj(phaseBetaAtN);
                case -1
                    oldLocal(n) = Q(n) * phaseBetaAtN;
                    newLocal(n) = Qd(n) * phaseBetaAtN;
                otherwise
                    oldLocal(n) = A(n) * phaseBetaAtN - B(n) * conj(phaseBetaAtN);
                    newLocal(n) = Ad(n) * phaseBetaAtN - Bd(n) * conj(phaseBetaAtN);
            end

            switch beta
                case 1
                    oldLocal(m) = P(m) * phaseAlphaAtM;
                    newLocal(m) = Pd(m) * phaseAlphaAtM;
                case -1
                    oldLocal(m) = Q(m) * conj(phaseAlphaAtM);
                    newLocal(m) = Qd(m) * conj(phaseAlphaAtM);
                otherwise
                    oldLocal(m) = A(m) * phaseAlphaAtM - B(m) * conj(phaseAlphaAtM);
                    newLocal(m) = Ad(m) * phaseAlphaAtM - Bd(m) * conj(phaseAlphaAtM);
            end

            [values, usedFallback] = addReplacementVector(values, prefactor, oldLocal, newLocal, H, cache, s, t, kind, tol);
            if usedFallback
                return;
            end
        end
    end
end
end

function [values, usedFallback] = addReplacementVector(values, prefactor, oldLocal, newLocal, H, cache, s, t, kind, tol)
usedFallback = false;
if any(abs(oldLocal) < tol)
    values = scalarFallback(H, cache, s, t, kind);
    usedFallback = true;
    return;
end
values = values + (prefactor * (newLocal ./ oldLocal)).';
end

function phase = phaseColumn(cache, alphaIdx, site, onesVec)
switch alphaIdx
    case 1
        phase = cache.phaseHalfPlus(:, site);
    case 2
        phase = cache.phaseHalfMinus(:, site);
    otherwise
        phase = onesVec;
end
end

function values = scalarFallback(H, cache, s, t, kind)
N = cache.N;
values = complex(zeros(1, N));
for site = 1:N
    values(site) = gcs.private.evaluateHamiltonianBranchPairBraDerivativeFromRaw( ...
        H, cache, s, t, site, kind);
end
end
