function Hfull = exactHamiltonian(H)
%GCS.EXACTHAMILTONIAN Exact Hilbert-space Hamiltonian for debugging and tests only.

if ~isstruct(H) || ~isfield(H, "N")
    error("gcs:exactHamiltonian:InvalidHamiltonian", ...
        "H must be a Hamiltonian struct created by gcs.makeHamiltonian or compatible helpers.");
end

N = H.N;
if N > 16
    warning("gcs:exactHamiltonian:LargeN", ...
        "exactHamiltonian is intended only for small systems (N <= 10).");
end

basis = gcs.private.basisData();
I = sparse(basis.I);
cartesian = { ...
    sparse(basis.cartesian(:, :, 1)), ...
    sparse(basis.cartesian(:, :, 2)), ...
    sparse(basis.cartesian(:, :, 3))};
dim = 2^N;
Hfull = sparse(dim, dim);

for idx = 1:numel(H.oneBody.coeff)
    ops = repmat({I}, 1, N);
    ops{H.oneBody.site(idx)} = cartesian{H.oneBody.op(idx)};
    Hfull = Hfull + H.oneBody.coeff(idx) * kronAll(ops);
end

for idx = 1:numel(H.twoBody.coeff)
    ops = repmat({I}, 1, N);
    ops{H.twoBody.site1(idx)} = cartesian{H.twoBody.op1(idx)};
    ops{H.twoBody.site2(idx)} = cartesian{H.twoBody.op2(idx)};
    Hfull = Hfull + H.twoBody.coeff(idx) * kronAll(ops);
end
end

function out = kronAll(ops)
out = sparse(1);
for k = 1:numel(ops)
    out = kron(out, ops{k});
end
end
