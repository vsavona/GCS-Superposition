function val = evaluateHamiltonianBranchPairBraZFromRaw(H, cache, s, t, zSites, tol)
if nargin < 6 || isempty(tol)
    tol = 1e-12;
end
zSites = unique(zSites(:)).';

braUp = reshape(cache.localSpinor(s, :, 1), [], 1);
braDown = reshape(cache.localSpinor(s, :, 2), [], 1);
ketUp = reshape(cache.localSpinor(t, :, 1), [], 1);
ketDown = reshape(cache.localSpinor(t, :, 2), [], 1);
A = conj(braUp) .* ketUp;
B = conj(braDown) .* ketDown;
P = conj(braUp) .* ketDown;
Q = conj(braDown) .* ketUp;
alphaValues = [1, -1, 0];

val = 0;
for idx = 1:numel(H.oneBody.coeff)
    n = H.oneBody.site(idx);
    op = H.oneBody.op(idx);
    termVal = 0;
    for aIdx = 1:3
        alpha = alphaValues(aIdx);
        ratio = 1;
        for site = zSites
            oldFactor = oneFactor(cache, A(site), B(site), P(site), Q(site), site, n, alpha, false);
            if abs(oldFactor) < tol
                val = gcs.private.evaluateHamiltonianBranchPair(H, cache, s, t, "BraZSites", zSites);
                return;
            end
            newFactor = oneFactor(cache, A(site), B(site), P(site), Q(site), site, n, alpha, true);
            ratio = ratio * (newFactor / oldFactor);
        end
        termVal = termVal + cache.R(n, op, aIdx) * cache.oneRaw(s, t, n, aIdx) * ratio;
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
            ratio = 1;
            for site = zSites
                oldFactor = twoFactor(cache, A(site), B(site), P(site), Q(site), site, n, m, alpha, beta, false);
                if abs(oldFactor) < tol
                    val = gcs.private.evaluateHamiltonianBranchPair(H, cache, s, t, "BraZSites", zSites);
                    return;
                end
                newFactor = twoFactor(cache, A(site), B(site), P(site), Q(site), site, n, m, alpha, beta, true);
                ratio = ratio * (newFactor / oldFactor);
            end
            termVal = termVal + cache.R(n, op1, aIdx) * cache.R(m, op2, bIdx) ...
                * cache.twoRaw(s, t, n, m, aIdx, bIdx) * ratio;
        end
    end
    val = val + H.twoBody.coeff(idx) * termVal;
end
end

function val = oneFactor(cache, A, B, P, Q, site, n, alpha, applyZ)
if applyZ
    B = -B;
    Q = -Q;
end

if alpha == 0
    if site == n
        val = A - B;
    else
        val = A + B;
    end
elseif alpha == 1
    if site == n
        val = P;
    else
        val = A * cache.phaseHalfPlus(site, n) + B * cache.phaseHalfMinus(site, n);
    end
else
    if site == n
        val = Q;
    else
        val = A * cache.phaseHalfMinus(site, n) + B * cache.phaseHalfPlus(site, n);
    end
end
end

function val = twoFactor(cache, A, B, P, Q, site, n, m, alpha, beta, applyZ)
if applyZ
    B = -B;
    Q = -Q;
end

tPhase = cache.params.M(n, m) / 2;
if site == n
    phaseBeta = exp(1i * beta * tPhase);
    if alpha == 0
        val = A * phaseBeta - B * conj(phaseBeta);
    elseif alpha == 1
        val = P * conj(phaseBeta);
    else
        val = Q * phaseBeta;
    end
elseif site == m
    phaseAlpha = exp(1i * alpha * tPhase);
    if beta == 0
        val = A * phaseAlpha - B * conj(phaseAlpha);
    elseif beta == 1
        val = P * phaseAlpha;
    else
        val = Q * conj(phaseAlpha);
    end
else
    phase = phaseForAlpha(cache, alpha, site, n) * phaseForAlpha(cache, beta, site, m);
    val = A * phase + B * conj(phase);
end
end

function phase = phaseForAlpha(cache, alpha, site, n)
switch alpha
    case 1
        phase = cache.phaseHalfPlus(site, n);
    case -1
        phase = cache.phaseHalfMinus(site, n);
    otherwise
        phase = 1;
end
end
