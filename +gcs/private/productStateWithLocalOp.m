function phiOut = productStateWithLocalOp(phi, n, op)
% Apply a single-site cartesian Pauli operator to row n.

basis = gcs.private.basisData();
phiOut = phi;
phiOut(n, :) = (basis.cartesian(:, :, gcs.private.opIndex(op)) * phi(n, :).').';
end
