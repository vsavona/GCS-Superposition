function [grad, E, cache] = gradient(params, H, opts)
%GCS.GRADIENT Analytic gradient for x, y, and M parameters.
%   Use opts.Backend = "optimized" or "legacy" for the cached mode.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(gcs.private.defaultGradientOptions(), opts);
mode = lower(string(opts.Mode));
backend = lower(string(opts.Backend));

if isempty(opts.Cache)
    [E, cache] = gcs.energy(params, H, struct("UseParallel", opts.UseParallel));
else
    cache = opts.Cache;
    if ~isfield(cache, "oneRaw") || ~isfield(cache, "twoRaw")
        cache = gcs.private.computeRawTables(cache, struct("UseParallel", opts.UseParallel));
    end
    if ~isfield(cache, "energy")
        [E, termCache] = gcs.private.evaluateHamiltonianFromCache(H, cache);
        E = real(E);
        cache.energy = E;
        cache.termCache = termCache;
    else
        E = cache.energy;
    end
end

switch mode
    case "safe"
        gradX = safeXGradient(H, cache);
        gradY = safeYGradient(H, cache);
        gradM = safeMGradient(H, cache);
    case "cached"
        switch backend
            case "legacy"
                gradX = cachedXGradientLegacy(H, cache, opts.FallbackTolerance);
                gradY = cachedYGradientLegacy(H, cache);
                gradM = cachedMGradientLegacy(H, cache, opts.FallbackTolerance);
            case "optimized"
                termData = gcs.private.prepareGradientTermData(H, cache);
                gradX = cachedXGradientOptimized(H, cache, termData, opts.FallbackTolerance);
                gradY = cachedYGradientLegacy(H, cache);
                gradM = cachedMGradientOptimized(H, cache, termData, opts.FallbackTolerance);
            otherwise
                error("gcs:gradient:UnknownBackend", ...
                    "Unknown cached-gradient backend '%s'.", opts.Backend);
        end
    otherwise
        error("gcs:gradient:UnknownMode", ...
            "Unknown gradient mode '%s'.", opts.Mode);
end

grad = struct("x", real(gradX), "y", real(gradY), "M", real(gradM));
grad.M = gcs.private.enforceSymmetricZeroDiag(grad.M);
end

function gradX = safeXGradient(H, cache)
basis = gcs.private.basisData();
N = cache.N;
gradX = zeros(N, 1);

for p = 1:N
    ket = cache.phi;
    ket(p, :) = (basis.Y * ket(p, :).').';
    val = gcs.private.evaluateHamiltonianGeneric(H, cache, cache.phi, ket);
    gradX(p) = 2 * imag(val);
end
end

function gradY = safeYGradient(H, cache)
N = cache.N;
gradY = zeros(N, 3);

for p = 1:N
    for c = 1:3
        total = 0;
        for k = 1:3
            coeff = cache.yGenerators(p, c, k);
            if abs(coeff) < 1e-14
                continue;
            end
            Htilde = gcs.commutatorWithLocalPauli(H, p, k);
            val = gcs.private.evaluateHamiltonianGeneric(Htilde, cache, cache.phi, cache.phi);
            total = total + coeff * real(-1i * val);
        end
        gradY(p, c) = total;
    end
end
end

function gradM = safeMGradient(H, cache)
N = cache.N;
gradM = zeros(N);

for p = 1:(N - 1)
    for q = (p + 1):N
        ket = cache.phi;
        ket(p, 2) = -ket(p, 2);
        ket(q, 2) = -ket(q, 2);
        val = gcs.private.evaluateHamiltonianGeneric(H, cache, cache.phi, ket);
        gradM(p, q) = 0.5 * imag(val);
        gradM(q, p) = gradM(p, q);
    end
end
end

function gradX = cachedXGradientLegacy(H, cache, tol)
basis = gcs.private.basisData();
N = cache.N;
gradX = zeros(N, 1);

for p = 1:N
    gradX(p) = cachedXGradientLegacySingle(H, cache, tol, p, basis);
end
end

function gradY = cachedYGradientLegacy(H, cache)
N = cache.N;
gradY = zeros(N, 3);
for p = 1:N
    for c = 1:3
        total = 0;
        for k = 1:3
            coeff = cache.yGenerators(p, c, k);
            if abs(coeff) < 1e-14
                continue;
            end
            Htilde = gcs.commutatorWithLocalPauli(H, p, k);
            val = gcs.private.evaluateHamiltonianFromCache(Htilde, cache);
            total = total + coeff * real(-1i * val);
        end
        gradY(p, c) = total;
    end
end
end

function gradM = cachedMGradientLegacy(H, cache, tol)
N = cache.N;
gradM = zeros(N);

for p = 1:(N - 1)
    for q = (p + 1):N
        gradM(p, q) = cachedMGradientLegacySingle(H, cache, tol, p, q);
        gradM(q, p) = gradM(p, q);
    end
end
end

function val = cachedXGradientLegacySingle(H, cache, tol, p, basis)
ket = cache.phi;
ket(p, :) = (basis.Y * ket(p, :).').';
total = 0;

for idx = 1:numel(H.oneBody.coeff)
    n = H.oneBody.site(idx);
    op = H.oneBody.op(idx);
    coeff = H.oneBody.coeff(idx);

    unstable = false;
    termVal = 0;
    for aIdx = 1:3
        alpha = gcs.private.alphaFromIndex(aIdx);
        baseRaw = cache.oneRaw(n, aIdx);
        if p == n
            oldFactor = gcs.private.localSigmaFactor(cache.phi(n, :), cache.phi(n, :), alpha);
            newFactor = gcs.private.localSigmaFactor(cache.phi(n, :), ket(n, :), alpha);
        else
            oldFactor = gcs.private.localDiagFactor(cache.phi(p, :), cache.phi(p, :), alpha * cache.params.M(p, n) / 2);
            newFactor = gcs.private.localDiagFactor(cache.phi(p, :), ket(p, :), alpha * cache.params.M(p, n) / 2);
        end

        if abs(oldFactor) < tol
            unstable = true;
            break;
        end
        termVal = termVal + cache.R(n, op, aIdx) * baseRaw * (newFactor / oldFactor);
    end

    if unstable
        termVal = gcs.private.expectationOneCartesianGeneric(cache, cache.phi, ket, n, op);
    end
    total = total + coeff * termVal;
end

for idx = 1:numel(H.twoBody.coeff)
    n = H.twoBody.site1(idx);
    m = H.twoBody.site2(idx);
    op1 = H.twoBody.op1(idx);
    op2 = H.twoBody.op2(idx);
    coeff = H.twoBody.coeff(idx);
    t = cache.params.M(n, m) / 2;

    unstable = false;
    termVal = 0;
    for aIdx = 1:3
        alpha = gcs.private.alphaFromIndex(aIdx);
        for bIdx = 1:3
            beta = gcs.private.alphaFromIndex(bIdx);
            baseRaw = cache.twoRaw(n, m, aIdx, bIdx);

            if p == n
                if alpha == 0
                    oldFactor = gcs.private.localZDiagFactor(cache.phi(n, :), cache.phi(n, :), beta * t);
                    newFactor = gcs.private.localZDiagFactor(cache.phi(n, :), ket(n, :), beta * t);
                else
                    oldFactor = gcs.private.localSigmaRightFactor(cache.phi(n, :), cache.phi(n, :), alpha, beta * t);
                    newFactor = gcs.private.localSigmaRightFactor(cache.phi(n, :), ket(n, :), alpha, beta * t);
                end
            elseif p == m
                if beta == 0
                    oldFactor = gcs.private.localZDiagFactor(cache.phi(m, :), cache.phi(m, :), alpha * t);
                    newFactor = gcs.private.localZDiagFactor(cache.phi(m, :), ket(m, :), alpha * t);
                else
                    oldFactor = gcs.private.localSigmaLeftFactor(cache.phi(m, :), cache.phi(m, :), beta, alpha * t);
                    newFactor = gcs.private.localSigmaLeftFactor(cache.phi(m, :), ket(m, :), beta, alpha * t);
                end
            else
                theta = alpha * cache.params.M(p, n) / 2 + beta * cache.params.M(p, m) / 2;
                oldFactor = gcs.private.localDiagFactor(cache.phi(p, :), cache.phi(p, :), theta);
                newFactor = gcs.private.localDiagFactor(cache.phi(p, :), ket(p, :), theta);
            end

            if abs(oldFactor) < tol
                unstable = true;
                break;
            end

            termVal = termVal + cache.R(n, op1, aIdx) * cache.R(m, op2, bIdx) ...
                * baseRaw * (newFactor / oldFactor);
        end
        if unstable
            break;
        end
    end

    if unstable
        termVal = gcs.private.expectationTwoCartesianGeneric(cache, cache.phi, ket, n, op1, m, op2);
    end

    total = total + coeff * termVal;
end

val = 2 * imag(total);
end

function val = cachedMGradientLegacySingle(H, cache, tol, p, q)
total = 0;

for idx = 1:numel(H.oneBody.coeff)
    n = H.oneBody.site(idx);
    op = H.oneBody.op(idx);
    coeff = H.oneBody.coeff(idx);
    termDeriv = 0;

    for aIdx = 1:3
        alpha = gcs.private.alphaFromIndex(aIdx);
        if alpha == 0
            continue;
        end
        if n ~= p && n ~= q
            continue;
        end
        other = q;
        if n == q
            other = p;
        end

        theta = alpha * cache.params.M(other, n) / 2;
        oldFactor = gcs.private.localDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);
        dFactor = 1i * alpha / 2 * gcs.private.localZDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);

        if abs(oldFactor) < tol
            derivative = directOneRawMDerivative(cache, n, alpha, other);
        else
            derivative = cache.oneRaw(n, aIdx) * (dFactor / oldFactor);
        end
        termDeriv = termDeriv + cache.R(n, op, aIdx) * derivative;
    end

    total = total + coeff * termDeriv;
end

for idx = 1:numel(H.twoBody.coeff)
    n = H.twoBody.site1(idx);
    m = H.twoBody.site2(idx);
    op1 = H.twoBody.op1(idx);
    op2 = H.twoBody.op2(idx);
    coeff = H.twoBody.coeff(idx);
    termDeriv = 0;

    intersects = ismember(p, [n, m]) || ismember(q, [n, m]);
    if ~intersects
        continue;
    end

    for aIdx = 1:3
        alpha = gcs.private.alphaFromIndex(aIdx);
        for bIdx = 1:3
            beta = gcs.private.alphaFromIndex(bIdx);
            baseRaw = cache.twoRaw(n, m, aIdx, bIdx);

            if p == n && q == m
                [oldN, dN, oldM, dM] = pairMatchedLocalDerivatives(cache, n, m, alpha, beta);
                if abs(oldN) < tol || abs(oldM) < tol
                    derivative = directTwoRawMDerivative(cache, n, m, alpha, beta, p, q);
                else
                    derivative = baseRaw * (dN / oldN + dM / oldM);
                end
            elseif p == n || q == n || p == m || q == m
                if p == n || q == n
                    other = p + q - n;
                    gamma = alpha;
                else
                    other = p + q - m;
                    gamma = beta;
                end
                theta = alpha * cache.params.M(other, n) / 2 + beta * cache.params.M(other, m) / 2;
                oldFactor = gcs.private.localDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);
                dFactor = 1i * gamma / 2 * gcs.private.localZDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);

                if abs(oldFactor) < tol
                    derivative = directTwoRawMDerivative(cache, n, m, alpha, beta, p, q);
                else
                    derivative = baseRaw * (dFactor / oldFactor);
                end
            else
                derivative = 0;
            end

            termDeriv = termDeriv + cache.R(n, op1, aIdx) * cache.R(m, op2, bIdx) * derivative;
        end
    end

    total = total + coeff * termDeriv;
end

val = real(total);
end

function gradX = cachedXGradientOptimized(H, cache, termData, tol)
N = cache.N;
gradX = zeros(N, 1);
Mhalf = cache.params.M / 2;
c = real(cache.c);
s = real(cache.s);
basis = gcs.private.basisData();

if ~isempty(H.oneBody.coeff)
    oneSites = termData.oneSite;
    oneWeight = termData.oneWeighted;
else
    oneSites = zeros(0, 1);
    oneWeight = complex(zeros(0, 3));
end

if ~isempty(H.twoBody.coeff)
    twoSite1 = termData.twoSite1;
    twoSite2 = termData.twoSite2;
    twoWeight = termData.twoWeighted;
    twoT = termData.twoT;
else
    twoSite1 = zeros(0, 1);
    twoSite2 = zeros(0, 1);
    twoWeight = complex(zeros(0, 3, 3));
    twoT = zeros(0, 1);
end

for p = 1:N
    cp = c(p);
    sp = s(p);
    c2p = cp * cp;
    s2p = sp * sp;
    csp = cp * sp;
    zp = c2p - s2p;

    if abs(cp) < tol || abs(sp) < tol || abs(zp) < tol
        gradX(p) = cachedXGradientLegacySingle(H, cache, tol, p, basis);
        continue;
    end

    total = 0;
    useLegacy = false;

    if ~isempty(oneSites)
        maskSelf = (oneSites == p);
        theta = Mhalf(p, oneSites).';
        oldPlus = c2p * exp(1i * theta) + s2p * exp(-1i * theta);
        oldMinus = conj(oldPlus);

        if any(abs(oldPlus(~maskSelf)) < tol)
            useLegacy = true;
        else
            ratioPlus = (2 * csp * sin(theta)) ./ oldPlus;
            ratioMinus = (-2 * csp * sin(theta)) ./ oldMinus;
            ratioZero = zeros(size(theta));
            ratioPlus(maskSelf) = 1i * cp / sp;
            ratioMinus(maskSelf) = -1i * sp / cp;
            ratioZero(maskSelf) = -2i * csp / zp;

            total = total + sum(oneWeight(:, 1) .* ratioPlus);
            total = total + sum(oneWeight(:, 2) .* ratioMinus);
            total = total + sum(oneWeight(:, 3) .* ratioZero);
        end
    end

    if useLegacy
        gradX(p) = cachedXGradientLegacySingle(H, cache, tol, p, basis);
        continue;
    end

    if ~isempty(twoSite1)
        maskN = (twoSite1 == p);
        maskM = (twoSite2 == p);
        maskO = ~(maskN | maskM);

        for aIdx = 1:3
            alpha = gcs.private.alphaFromIndex(aIdx);
            for bIdx = 1:3
                beta = gcs.private.alphaFromIndex(bIdx);
                ratio = complex(zeros(numel(twoSite1), 1));

                if any(maskO)
                    theta = alpha * Mhalf(p, twoSite1(maskO)).' + beta * Mhalf(p, twoSite2(maskO)).';
                    oldDiag = c2p * exp(1i * theta) + s2p * exp(-1i * theta);
                    if any(abs(oldDiag) < tol)
                        useLegacy = true;
                        break;
                    end
                    ratio(maskO) = (2 * csp * sin(theta)) ./ oldDiag;
                end

                if any(maskN)
                    if alpha == 0
                        theta = beta * twoT(maskN);
                        oldLocal = c2p * exp(1i * theta) - s2p * exp(-1i * theta);
                        if any(abs(oldLocal) < tol)
                            useLegacy = true;
                            break;
                        end
                        ratio(maskN) = (-2i * csp * cos(theta)) ./ oldLocal;
                    elseif alpha == 1
                        ratio(maskN) = 1i * cp / sp;
                    else
                        ratio(maskN) = -1i * sp / cp;
                    end
                end

                if any(maskM)
                    if beta == 0
                        theta = alpha * twoT(maskM);
                        oldLocal = c2p * exp(1i * theta) - s2p * exp(-1i * theta);
                        if any(abs(oldLocal) < tol)
                            useLegacy = true;
                            break;
                        end
                        ratio(maskM) = (-2i * csp * cos(theta)) ./ oldLocal;
                    elseif beta == 1
                        ratio(maskM) = 1i * cp / sp;
                    else
                        ratio(maskM) = -1i * sp / cp;
                    end
                end

                total = total + sum(squeeze(twoWeight(:, aIdx, bIdx)) .* ratio);
            end
            if useLegacy
                break;
            end
        end
    end

    if useLegacy
        gradX(p) = cachedXGradientLegacySingle(H, cache, tol, p, basis);
        continue;
    end

    gradX(p) = 2 * imag(total);
end
end

function gradM = cachedMGradientOptimized(H, cache, termData, tol)
N = cache.N;
gradM = zeros(N);

for p = 1:(N - 1)
    oneIdxP = termData.oneIdxBySite{p};
    twoIdxP = termData.twoIdxBySite{p};
    for q = (p + 1):N
        total = 0;

        relevantOne = [oneIdxP; termData.oneIdxBySite{q}];
        for idxPos = 1:numel(relevantOne)
            idx = relevantOne(idxPos);
            n = termData.oneSite(idx);
            if n == p
                other = q;
            else
                other = p;
            end

            for aIdx = 1:2
                alpha = gcs.private.alphaFromIndex(aIdx);
                theta = alpha * cache.params.M(other, n) / 2;
                oldFactor = gcs.private.localDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);
                if abs(oldFactor) < tol
                    gradM(p, q) = cachedMGradientLegacySingle(H, cache, tol, p, q);
                    gradM(q, p) = gradM(p, q);
                    total = [];
                    break;
                end
                dFactor = 1i * alpha / 2 * gcs.private.localZDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);
                total = total + termData.oneWeighted(idx, aIdx) * (dFactor / oldFactor);
            end
            if isempty(total)
                break;
            end
        end
        if isempty(total)
            continue;
        end

        relevantTwo = unique([twoIdxP; termData.twoIdxBySite{q}], 'stable');
        for idxPos = 1:numel(relevantTwo)
            idx = relevantTwo(idxPos);
            n = termData.twoSite1(idx);
            m = termData.twoSite2(idx);
            t = termData.twoT(idx);

            for aIdx = 1:3
                alpha = gcs.private.alphaFromIndex(aIdx);
                for bIdx = 1:3
                    beta = gcs.private.alphaFromIndex(bIdx);
                    baseWeighted = termData.twoWeighted(idx, aIdx, bIdx);

                    if n == p && m == q
                        [oldN, dN, oldM, dM] = pairMatchedLocalDerivatives(cache, n, m, alpha, beta);
                        if abs(oldN) < tol || abs(oldM) < tol
                            gradM(p, q) = cachedMGradientLegacySingle(H, cache, tol, p, q);
                            gradM(q, p) = gradM(p, q);
                            total = [];
                            break;
                        end
                        derivativeFactor = dN / oldN + dM / oldM;
                    else
                        if n == p || n == q
                            other = p + q - n;
                            gamma = alpha;
                        else
                            other = p + q - m;
                            gamma = beta;
                        end
                        theta = alpha * cache.params.M(other, n) / 2 + beta * cache.params.M(other, m) / 2;
                        oldFactor = gcs.private.localDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);
                        if abs(oldFactor) < tol
                            gradM(p, q) = cachedMGradientLegacySingle(H, cache, tol, p, q);
                            gradM(q, p) = gradM(p, q);
                            total = [];
                            break;
                        end
                        dFactor = 1i * gamma / 2 * gcs.private.localZDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);
                        derivativeFactor = dFactor / oldFactor;
                    end

                    total = total + baseWeighted * derivativeFactor;
                end
                if isempty(total)
                    break;
                end
            end
            if isempty(total)
                break;
            end
        end

        if ~isempty(total)
            gradM(p, q) = real(total);
            gradM(q, p) = gradM(p, q);
        end
    end
end
end

function derivative = directOneRawMDerivative(cache, n, alpha, other)
local = ones(cache.N, 1);
for k = 1:cache.N
    if k == n
        local(k) = gcs.private.localSigmaFactor(cache.phi(k, :), cache.phi(k, :), alpha);
    else
        theta = alpha * cache.params.M(k, n) / 2;
        local(k) = gcs.private.localDiagFactor(cache.phi(k, :), cache.phi(k, :), theta);
    end
end
theta = alpha * cache.params.M(other, n) / 2;
local(other) = 1i * alpha / 2 * gcs.private.localZDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);
derivative = prod(local);
end

function [oldN, dN, oldM, dM] = pairMatchedLocalDerivatives(cache, n, m, alpha, beta)
t = cache.params.M(n, m) / 2;

if alpha == 0
    oldN = gcs.private.localZDiagFactor(cache.phi(n, :), cache.phi(n, :), beta * t);
    dN = 1i * beta / 2 * gcs.private.localDiagFactor(cache.phi(n, :), cache.phi(n, :), beta * t);
else
    oldN = gcs.private.localSigmaRightFactor(cache.phi(n, :), cache.phi(n, :), alpha, beta * t);
    dN = -1i * alpha * beta / 2 * oldN;
end

if beta == 0
    oldM = gcs.private.localZDiagFactor(cache.phi(m, :), cache.phi(m, :), alpha * t);
    dM = 1i * alpha / 2 * gcs.private.localDiagFactor(cache.phi(m, :), cache.phi(m, :), alpha * t);
else
    oldM = gcs.private.localSigmaLeftFactor(cache.phi(m, :), cache.phi(m, :), beta, alpha * t);
    dM = 1i * alpha * beta / 2 * oldM;
end
end

function derivative = directTwoRawMDerivative(cache, n, m, alpha, beta, p, q)
local = ones(cache.N, 1);
t = cache.params.M(n, m) / 2;

for k = 1:cache.N
    if k == n
        if alpha == 0
            local(k) = gcs.private.localZDiagFactor(cache.phi(k, :), cache.phi(k, :), beta * t);
        else
            local(k) = gcs.private.localSigmaRightFactor(cache.phi(k, :), cache.phi(k, :), alpha, beta * t);
        end
    elseif k == m
        if beta == 0
            local(k) = gcs.private.localZDiagFactor(cache.phi(k, :), cache.phi(k, :), alpha * t);
        else
            local(k) = gcs.private.localSigmaLeftFactor(cache.phi(k, :), cache.phi(k, :), beta, alpha * t);
        end
    else
        theta = alpha * cache.params.M(k, n) / 2 + beta * cache.params.M(k, m) / 2;
        local(k) = gcs.private.localDiagFactor(cache.phi(k, :), cache.phi(k, :), theta);
    end
end

if p == n && q == m
    [oldN, dN, oldM, dM] = pairMatchedLocalDerivatives(cache, n, m, alpha, beta);
    local(n) = dN;
    derivativeN = prod(local);
    local(n) = oldN;
    local(m) = dM;
    derivativeM = prod(local);
    derivative = derivativeN + derivativeM;
    return;
end

if p == n || q == n
    other = p + q - n;
    gamma = alpha;
else
    other = p + q - m;
    gamma = beta;
end
theta = alpha * cache.params.M(other, n) / 2 + beta * cache.params.M(other, m) / 2;
local(other) = 1i * gamma / 2 * gcs.private.localZDiagFactor(cache.phi(other, :), cache.phi(other, :), theta);
derivative = prod(local);
end
