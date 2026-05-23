function [grad, E, cache] = superpositionGradient(params, H, opts)
%GCS.SUPERPOSITIONGRADIENT Fixed-amplitude nonlinear Rayleigh gradient.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(struct( ...
    "Cache", [], ...
    "BarrierKappa", 0, ...
    "GramTolerance", 1e-10, ...
    "DebugTolerance", 1e-8, ...
    "useParallel", false), opts);

if isempty(opts.Cache) || ~isfield(opts.Cache, "HBranch")
    [E, cache] = gcs.superpositionEnergy(params, H, struct("useParallel", opts.useParallel));
else
    cache = opts.Cache;
    if ~isfield(cache, "energy") || ~isfield(cache, "norm")
        [E, cache] = gcs.superpositionEnergy(params, H, struct( ...
            "Cache", cache, "useParallel", opts.useParallel));
    else
        E = cache.energy;
    end
end
cache = gcs.private.computeSuperpositionRawTables(cache, H, struct("useParallel", opts.useParallel));

ns = cache.ns;
N = cache.N;
c = cache.params.c(:);
normVal = cache.norm;

gradTheta = zeros(ns, N);
gradPhi = zeros(ns, N);
gradY = zeros(N, 3);
gradM = zeros(N);

if shouldUseParallel(opts, ns)
    parfor r = 1:ns
        [thetaRow, phiRow] = branchShapeGradientRows(H, cache, c, E, normVal, r);
        gradTheta(r, :) = thetaRow;
        gradPhi(r, :) = phiRow;
    end
else
    for r = 1:ns
        [thetaRow, phiRow] = branchShapeGradientRows(H, cache, c, E, normVal, r);
        gradTheta(r, :) = thetaRow;
        gradPhi(r, :) = phiRow;
    end
end

if N > 1
    if shouldUseParallel(opts, ns)
        hZSlices = complex(zeros(N, N, ns));
        sZSlices = complex(zeros(N, N, ns));
        parfor s = 1:ns
            [hZSlice, sZSlice] = zGradientSlices(H, cache, c, s);
            hZSlices(:, :, s) = hZSlice;
            sZSlices(:, :, s) = sZSlice;
        end
        hZAll = sum(hZSlices, 3);
        sZAll = sum(sZSlices, 3);
    else
        hZAll = complex(zeros(N));
        sZAll = complex(zeros(N));
        for s = 1:ns
            [hZSlice, sZSlice] = zGradientSlices(H, cache, c, s);
            hZAll = hZAll + hZSlice;
            sZAll = sZAll + sZSlice;
        end
    end
    gradM = 2 * real((1i / 4) * (hZAll - E * sZAll)) / normVal;
end

for n = 1:N
    for yc = 1:3
        total = 0;
        for cart = 1:3
            coeff = cache.yGenerators(n, yc, cart);
            if abs(coeff) < 1e-14
                continue;
            end
            Htilde = gcs.commutatorWithLocalPauli(H, n, cart);
            hMat = branchMatrixForHamiltonian(Htilde, cache, opts.useParallel);
            weighted = c' * hMat * c;
            contrib = coeff * (-1i * weighted / normVal);
            total = total + contrib;
        end
        if abs(imag(total)) > opts.DebugTolerance * max(1, abs(real(total)))
            warning("gcs:superpositionGradient:ImaginaryYResidual", ...
                "Imaginary residual %.3e in y-gradient at (%d,%d).", imag(total), n, yc);
        end
        gradY(n, yc) = real(total);
    end
end

grad = struct("theta", gradTheta, "phi", gradPhi, "y", gradY, ...
    "M", gcs.private.enforceSymmetricZeroDiag(gradM));

kappa = opts.BarrierKappa;
if kappa ~= 0
    grad = applyLogDetBarrierGradient(grad, cache, kappa, opts.GramTolerance);
end
end

function [thetaRow, phiRow] = branchShapeGradientRows(H, cache, c, E, normVal, r)
N = cache.N;
hTheta = complex(zeros(1, N));
sTheta = complex(zeros(1, N));
hPhi = complex(zeros(1, N));
sPhi = complex(zeros(1, N));
for t = 1:cache.ns
    hTheta = hTheta + c(t) * gcs.private.evaluateHamiltonianBranchPairAllBraDerivativesFromRaw( ...
        H, cache, r, t, "theta");
    sTheta = sTheta + c(t) * gcs.private.superpositionOverlapAllBraDerivatives( ...
        cache, r, t, "theta");
    hPhi = hPhi + c(t) * gcs.private.evaluateHamiltonianBranchPairAllBraDerivativesFromRaw( ...
        H, cache, r, t, "phi");
    sPhi = sPhi + c(t) * gcs.private.superpositionOverlapAllBraDerivatives( ...
        cache, r, t, "phi");
end
thetaRow = 2 * real(conj(c(r)) * (hTheta - E * sTheta)) / normVal;
phiRow = 2 * real(conj(c(r)) * (hPhi - E * sPhi)) / normVal;
end

function [hZSlice, sZSlice] = zGradientSlices(H, cache, c, s)
N = cache.N;
hZSlice = complex(zeros(N));
sZSlice = complex(zeros(N));
for t = 1:cache.ns
    weight = conj(c(s)) * c(t);
    hZSlice = hZSlice + weight * gcs.private.evaluateHamiltonianBranchPairAllBraZPairsFromRaw( ...
        H, cache, s, t);
    sZSlice = sZSlice + weight * gcs.private.superpositionOverlapAllBraZPairs(cache, s, t);
end
end

function Hmat = branchMatrixForHamiltonian(H, cache, useParallel)
ns = cache.ns;
Hmat = complex(zeros(ns));
if useParallel && ns > 1 && gcs.private.isParallelAvailable()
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

function tf = shouldUseParallel(opts, ns)
tf = isfield(opts, "useParallel") && logical(opts.useParallel) ...
    && ns > 1 && gcs.private.isParallelAvailable();
end

function grad = applyLogDetBarrierGradient(grad, cache, kappa, gramTolerance)
S = 0.5 * (cache.S + cache.S');
[L, p] = chol(S, "lower");
if p ~= 0 || min(real(diag(L))) <= gramTolerance
    error("gcs:superpositionGradient:IndefiniteGramForBarrier", ...
        "Cannot evaluate log-det barrier gradient because S is not positive definite.");
end

ns = cache.ns;
N = cache.N;
for r = 1:ns
    e = zeros(ns, 1);
    e(r) = 1;
    sinvCol = L' \ (L \ e);
    for k = 1:N
        dTheta = struct("site", k, "kind", "theta");
        dPhi = struct("site", k, "kind", "phi");
        dlogTheta = 0;
        dlogPhi = 0;
        for t = 1:ns
            dlogTheta = dlogTheta + sinvCol(t) * gcs.private.superpositionOverlap( ...
                cache, r, t, "BraDerivative", dTheta);
            dlogPhi = dlogPhi + sinvCol(t) * gcs.private.superpositionOverlap( ...
                cache, r, t, "BraDerivative", dPhi);
        end
        grad.theta(r, k) = grad.theta(r, k) - kappa * 2 * real(dlogTheta);
        grad.phi(r, k) = grad.phi(r, k) - kappa * 2 * real(dlogPhi);
    end
end
end
