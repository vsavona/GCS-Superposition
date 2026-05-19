function val = expectationTwoCartesianGeneric(core, phiBra, phiKet, n, op1, m, op2)
op1Idx = gcs.private.opIndex(op1);
op2Idx = gcs.private.opIndex(op2);

if n == m
    delta = double(op1Idx == op2Idx);
    val = delta;
    if op1Idx ~= op2Idx
        epsVal = gcs.private.leviCivita(op1Idx, op2Idx);
        if epsVal ~= 0
            other = 6 - op1Idx - op2Idx;
            val = val + 1i * epsVal * gcs.private.expectationOneCartesianGeneric( ...
                core, phiBra, phiKet, n, other);
        end
    end
    return;
end

if n > m
    val = gcs.private.expectationTwoCartesianGeneric(core, phiBra, phiKet, m, op2Idx, n, op1Idx);
    return;
end

val = 0;
t = core.params.M(n, m) / 2;
for aIdx = 1:3
    alpha = gcs.private.alphaFromIndex(aIdx);
    for bIdx = 1:3
        beta = gcs.private.alphaFromIndex(bIdx);
        local = zeros(core.N, 1);
        for k = 1:core.N
            if k == n
                if alpha == 0
                    local(k) = gcs.private.localZDiagFactor(phiBra(k, :), phiKet(k, :), beta * t);
                else
                    local(k) = gcs.private.localSigmaRightFactor(phiBra(k, :), phiKet(k, :), alpha, beta * t);
                end
            elseif k == m
                if beta == 0
                    local(k) = gcs.private.localZDiagFactor(phiBra(k, :), phiKet(k, :), alpha * t);
                else
                    local(k) = gcs.private.localSigmaLeftFactor(phiBra(k, :), phiKet(k, :), beta, alpha * t);
                end
            else
                theta = alpha * core.params.M(k, n) / 2 + beta * core.params.M(k, m) / 2;
                local(k) = gcs.private.localDiagFactor(phiBra(k, :), phiKet(k, :), theta);
            end
        end
        raw = prod(local);
        val = val + core.R(n, op1Idx, aIdx) * core.R(m, op2Idx, bIdx) * raw;
    end
end
end
