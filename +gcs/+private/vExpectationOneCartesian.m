function val = vExpectationOneCartesian(cache, n, op)
row = gcs.private.cartesianSphericalRow(op);
val = sum(row .* cache.oneRaw(n, :));
end
