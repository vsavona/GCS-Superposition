function val = expectationOneCartesianFromCache(cache, n, op)
opIdx = gcs.private.opIndex(op);
val = sum(reshape(cache.R(n, opIdx, :), 1, []) .* cache.oneRaw(n, :));
end
