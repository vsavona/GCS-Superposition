function val = superpositionTwoLocalFactor(cache, braRow, ketRow, site, n, m, alpha, beta)
t = cache.params.M(n, m) / 2;
if site == n
    if alpha == 0
        val = gcs.private.localZDiagFactor(braRow, ketRow, beta * t);
    else
        val = gcs.private.localSigmaRightFactor(braRow, ketRow, alpha, beta * t);
    end
elseif site == m
    if beta == 0
        val = gcs.private.localZDiagFactor(braRow, ketRow, alpha * t);
    else
        val = gcs.private.localSigmaLeftFactor(braRow, ketRow, beta, alpha * t);
    end
else
    theta = alpha * cache.params.M(site, n) / 2 + beta * cache.params.M(site, m) / 2;
    val = gcs.private.localDiagFactor(braRow, ketRow, theta);
end
end
