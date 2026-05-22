function val = superpositionOneLocalFactor(cache, braRow, ketRow, site, opSite, alpha)
if alpha == 0
    if site == opSite
        val = gcs.private.localSigmaFactor(braRow, ketRow, 0);
    else
        val = conj(braRow) * ketRow.';
    end
else
    if site == opSite
        val = gcs.private.localSigmaFactor(braRow, ketRow, alpha);
    else
        val = gcs.private.localDiagFactor(braRow, ketRow, alpha * cache.params.M(site, opSite) / 2);
    end
end
end
