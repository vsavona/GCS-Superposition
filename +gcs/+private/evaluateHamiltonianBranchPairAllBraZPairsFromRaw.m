function table = evaluateHamiltonianBranchPairAllBraZPairsFromRaw(H, cache, s, t, tol)
%EVALUATEHAMILTONIANBRANCHPAIRALLBRAZPAIRSFROMRAW All Z_p Z_q bra insertions.
%   table(p,q) is <phi_s| Z_p Z_q V' U' H U V |phi_t>.  The routine
%   batches the M-gradient replacement ratios so the Hamiltonian is walked
%   once per branch pair rather than once per M(p,q).

if nargin < 6 || isempty(tol)
    tol = 1e-12;
end

N = cache.N;
table = complex(zeros(N));

braUp = reshape(cache.localSpinor(s, :, 1), [], 1);
braDown = reshape(cache.localSpinor(s, :, 2), [], 1);
ketUp = reshape(cache.localSpinor(t, :, 1), [], 1);
ketDown = reshape(cache.localSpinor(t, :, 2), [], 1);

A = conj(braUp) .* ketUp;
B = conj(braDown) .* ketDown;
P = conj(braUp) .* ketDown;
Q = conj(braDown) .* ketUp;
overlap = A + B;
z = A - B;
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
                newLocal = A .* cache.phaseHalfPlus(:, n) - B .* cache.phaseHalfMinus(:, n);
                oldLocal(n) = P(n);
                newLocal(n) = P(n);
            case -1
                oldLocal = A .* cache.phaseHalfMinus(:, n) + B .* cache.phaseHalfPlus(:, n);
                newLocal = A .* cache.phaseHalfMinus(:, n) - B .* cache.phaseHalfPlus(:, n);
                oldLocal(n) = Q(n);
                newLocal(n) = -Q(n);
            otherwise
                oldLocal = overlap;
                newLocal = z;
                oldLocal(n) = z(n);
                newLocal(n) = overlap(n);
        end
        [table, usedFallback] = addReplacementOuter(table, prefactor, oldLocal, newLocal, H, cache, s, t, tol);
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
            newLocal = A .* phasePair - B .* conj(phasePair);

            phaseBetaAtN = exp(1i * beta * tPhase);
            switch alpha
                case 1
                    oldLocal(n) = P(n) * conj(phaseBetaAtN);
                    newLocal(n) = oldLocal(n);
                case -1
                    oldLocal(n) = Q(n) * phaseBetaAtN;
                    newLocal(n) = -oldLocal(n);
                otherwise
                    oldLocal(n) = A(n) * phaseBetaAtN - B(n) * conj(phaseBetaAtN);
                    newLocal(n) = A(n) * phaseBetaAtN + B(n) * conj(phaseBetaAtN);
            end

            switch beta
                case 1
                    oldLocal(m) = P(m) * phaseAlphaAtM;
                    newLocal(m) = oldLocal(m);
                case -1
                    oldLocal(m) = Q(m) * conj(phaseAlphaAtM);
                    newLocal(m) = -oldLocal(m);
                otherwise
                    oldLocal(m) = A(m) * phaseAlphaAtM - B(m) * conj(phaseAlphaAtM);
                    newLocal(m) = A(m) * phaseAlphaAtM + B(m) * conj(phaseAlphaAtM);
            end

            [table, usedFallback] = addReplacementOuter(table, prefactor, oldLocal, newLocal, H, cache, s, t, tol);
            if usedFallback
                return;
            end
        end
    end
end

table(1:N+1:end) = diagValueFallback(H, cache, s, t);
end

function [table, usedFallback] = addReplacementOuter(table, prefactor, oldLocal, newLocal, H, cache, s, t, tol)
usedFallback = false;
if any(abs(oldLocal) < tol)
    table = scalarFallback(H, cache, s, t);
    usedFallback = true;
    return;
end
ratio = newLocal ./ oldLocal;
table = table + prefactor * (ratio * ratio.');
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

function table = scalarFallback(H, cache, s, t)
N = cache.N;
table = complex(zeros(N));
for p = 1:N
    for q = p+1:N
        val = gcs.private.evaluateHamiltonianBranchPairBraZFromRaw(H, cache, s, t, [p, q]);
        table(p, q) = val;
        table(q, p) = val;
    end
end
table(1:N+1:end) = diagValueFallback(H, cache, s, t);
end

function val = diagValueFallback(H, cache, s, t)
val = gcs.private.evaluateHamiltonianBranchPairFromRaw(H, cache, s, t);
end
