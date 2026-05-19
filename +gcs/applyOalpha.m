function phiOut = applyOalpha(phi, M, m, alpha)
%GCS.APPLYOALPHA Apply the diagonal product operator from V^\dagger sigma_alpha V.
%   For V(M) = exp[-i/4 sum_{n<m} M(n,m) Z_n Z_m], the exact conjugation gives
%   remote phases exp( +/- i alpha M(j,m) / 2 ). This matches exact operator
%   algebra and the full-Hilbert-space checks used in the test suite.

arguments
    phi (:,2) double
    M (:,:) double
    m (1,1) double {mustBeInteger, mustBePositive}
    alpha (1,1) double {mustBeMember(alpha, [-1 0 1])}
end

N = size(phi, 1);
if ~isequal(size(M), [N, N])
    error("gcs:applyOalpha:SizeMismatch", ...
        "M must be %d-by-%d to match phi.", N, N);
end
if m > N
    error("gcs:applyOalpha:IndexOutOfRange", ...
        "Site index m=%d exceeds N=%d.", m, N);
end

if alpha == 0
    phiOut = phi;
    return;
end

theta = alpha * M(:, m) / 2;
phaseUp = exp(1i * theta);
phaseDown = conj(phaseUp);

phiOut = phi;
phiOut(:, 1) = phaseUp .* phiOut(:, 1);
phiOut(:, 2) = phaseDown .* phiOut(:, 2);
end
