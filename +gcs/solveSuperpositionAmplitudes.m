function [c, E, info] = solveSuperpositionAmplitudes(Hmat, S, opts)
%GCS.SOLVESUPERPOSITIONAMPLITUDES Lowest Hermitian generalized eigenpair.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(struct("GramTolerance", 1e-10), opts);

Hmat = 0.5 * (Hmat + Hmat');
S = 0.5 * (S + S');

[L, p] = chol(S, "lower");
info = struct("success", false, "cholFlag", p, "minGramEigenvalue", NaN);
if p ~= 0
    info.minGramEigenvalue = min(real(eig(full(S))));
    error("gcs:solveSuperpositionAmplitudes:IndefiniteGram", ...
        "The branch Gram matrix is not positive definite.");
end

diagL = real(diag(L));
minDiag = min(diagL);
if minDiag <= opts.GramTolerance
    info.minGramEigenvalue = min(real(eig(full(S))));
    error("gcs:solveSuperpositionAmplitudes:IllConditionedGram", ...
        "The branch Gram matrix Cholesky diagonal is below GramTolerance.");
end

A = L \ Hmat / L';
A = 0.5 * (A + A');
[U, D] = eig(full(A), "vector");
[E, idx] = min(real(D));
u = U(:, idx);
c = L' \ u;
c = c / sqrt(real(c' * S * c));

[~, imax] = max(abs(c));
phase = angle(c(imax));
c = c * exp(-1i * phase);
if real(c(imax)) < 0
    c = -c;
end

info.success = true;
info.cholFlag = 0;
info.minGramEigenvalue = min(real(eig(full(S))));
info.transformedHamiltonian = A;
end
