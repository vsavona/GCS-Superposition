function val = vExpectationTwoCartesian(cache, n, op1, m, op2)
op1Idx = gcs.private.opIndex(op1);
op2Idx = gcs.private.opIndex(op2);

if n == m
    delta = double(op1Idx == op2Idx);
    val = delta;
    if op1Idx ~= op2Idx
        epsVal = gcs.private.leviCivita(op1Idx, op2Idx);
        if epsVal ~= 0
            other = 6 - op1Idx - op2Idx;
            val = val + 1i * epsVal * gcs.private.vExpectationOneCartesian(cache, n, other);
        end
    end
    return;
end

if n > m
    val = gcs.private.vExpectationTwoCartesian(cache, m, op2Idx, n, op1Idx);
    return;
end

row1 = gcs.private.cartesianSphericalRow(op1Idx);
row2 = gcs.private.cartesianSphericalRow(op2Idx);
block = squeeze(cache.twoRaw(n, m, :, :));
val = row1 * block * row2.';
end
