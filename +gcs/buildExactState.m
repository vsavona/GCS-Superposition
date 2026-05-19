function psi = buildExactState(params)
%GCS.BUILDEXACTSTATE Exact Hilbert-space state for debugging and tests only.

gcs.private.assertValidParams(params);
N = numel(params.x);
if N > 10
    warning("gcs:buildExactState:LargeN", ...
        "buildExactState is intended only for small systems (N <= 10).");
end

basis = gcs.private.basisData();
phi = gcs.localPhi(params.x);
psi = phi(1, :).';
for n = 2:N
    psi = kron(psi, phi(n, :).');
end

dim = 2^N;
bits = dec2bin(0:(dim - 1), N) - '0';
zVals = 1 - 2 * bits;
phase = zeros(dim, 1);
for idx = 1:dim
    z = zVals(idx, :).';
    phase(idx) = exp(-1i / 4 * 0.5 * z.' * params.M * z);
end
psi = phase .* psi;

U = 1;
for n = 1:N
    u = expm(-1i * (params.y(n, 1) * basis.X + params.y(n, 2) * basis.Y + params.y(n, 3) * basis.Z));
    U = kron(U, u);
end
psi = U * psi;
psi = psi / norm(psi);
end
