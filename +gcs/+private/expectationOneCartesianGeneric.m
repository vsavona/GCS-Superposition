function val = expectationOneCartesianGeneric(core, phiBra, phiKet, n, op)
opIdx = gcs.private.opIndex(op);
val = 0;

for aIdx = 1:3
    alpha = gcs.private.alphaFromIndex(aIdx);
    if alpha == 0
        local = sum(conj(phiBra) .* phiKet, 2);
        local(n) = gcs.private.localSigmaFactor(phiBra(n, :), phiKet(n, :), 0);
        raw = prod(local);
    else
        local = zeros(core.N, 1);
        for k = 1:core.N
            if k == n
                local(k) = gcs.private.localSigmaFactor(phiBra(k, :), phiKet(k, :), alpha);
            else
                local(k) = gcs.private.localDiagFactor( ...
                    phiBra(k, :), phiKet(k, :), alpha * core.params.M(k, n) / 2);
            end
        end
        raw = prod(local);
    end
    val = val + core.R(n, opIdx, aIdx) * raw;
end
end
