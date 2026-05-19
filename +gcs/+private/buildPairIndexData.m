function pairData = buildPairIndexData(N)
pairs = zeros(N * (N - 1) / 2, 2);
indexMap = zeros(N, N);
idx = 0;
for q = 2:N
    for p = 1:(q - 1)
        idx = idx + 1;
        pairs(idx, :) = [p, q];
        indexMap(p, q) = idx;
        indexMap(q, p) = idx;
    end
end
pairData = struct("pairs", pairs, "indexMap", indexMap);
end
