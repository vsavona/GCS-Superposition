function val = expectationTwoCartesianFromCache(cache, n, op1, m, op2)
op1Idx = gcs.private.opIndex(op1);
op2Idx = gcs.private.opIndex(op2);

if n == m
    delta = double(op1Idx == op2Idx);
    val = delta;
    if op1Idx ~= op2Idx
        epsVal = gcs.private.leviCivita(op1Idx, op2Idx);
        if epsVal ~= 0
            other = 6 - op1Idx - op2Idx;
            val = val + 1i * epsVal * gcs.private.expectationOneCartesianFromCache(cache, n, other);
        end
    end
    return;
end

if n > m
    val = gcs.private.expectationTwoCartesianFromCache(cache, m, op2Idx, n, op1Idx);
    return;
end

R1 = reshape(cache.R(n, op1Idx, :), 1, 3);
R2 = reshape(cache.R(m, op2Idx, :), 1, 3);
block = squeeze(cache.twoRaw(n, m, :, :));
val = R1 * block * R2.';
end
