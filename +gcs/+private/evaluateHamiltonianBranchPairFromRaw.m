function val = evaluateHamiltonianBranchPairFromRaw(H, cache, s, t)
val = 0;

for idx = 1:numel(H.oneBody.coeff)
    n = H.oneBody.site(idx);
    op = H.oneBody.op(idx);
    raw = reshape(cache.oneRaw(s, t, n, :), 1, 3);
    R = reshape(cache.R(n, op, :), 1, 3);
    val = val + H.oneBody.coeff(idx) * sum(R .* raw);
end

for idx = 1:numel(H.twoBody.coeff)
    n = H.twoBody.site1(idx);
    m = H.twoBody.site2(idx);
    op1 = H.twoBody.op1(idx);
    op2 = H.twoBody.op2(idx);
    R1 = reshape(cache.R(n, op1, :), 1, 3);
    R2 = reshape(cache.R(m, op2, :), 1, 3);
    block = squeeze(cache.twoRaw(s, t, n, m, :, :));
    val = val + H.twoBody.coeff(idx) * (R1 * block * R2.');
end
end
