function rowData = computeRawRowsForSite(cache, n)
N = cache.N;
rowData = complex(zeros(3, 3, N - n));
phaseN = cache.phaseHalfPlus(:, n);

for m = (n + 1):N
    phaseM = cache.phaseHalfPlus(:, m);
    slice = complex(zeros(3, 3));
    t = cache.params.M(n, m) / 2;

    for aIdx = 1:3
        alpha = gcs.private.alphaFromIndex(aIdx);
        for bIdx = 1:3
            beta = gcs.private.alphaFromIndex(bIdx);

            if alpha == 0 && beta == 0
                slice(aIdx, bIdx) = cache.zLocal(n) * cache.zLocal(m);
                continue;
            end

            phasePair = ones(N, 1);
            if alpha ~= 0
                if alpha == 1
                    phasePair = phasePair .* phaseN;
                else
                    phasePair = phasePair .* conj(phaseN);
                end
            end
            if beta ~= 0
                if beta == 1
                    phasePair = phasePair .* phaseM;
                else
                    phasePair = phasePair .* conj(phaseM);
                end
            end

            base = cache.c2 .* phasePair + cache.s2 .* conj(phasePair);
            total = prod(base);

            thetaN = beta * t;
            thetaM = alpha * t;
            baseN = gcs.private.localDiagFactor(cache.phi(n, :), cache.phi(n, :), thetaN);
            baseM = gcs.private.localDiagFactor(cache.phi(m, :), cache.phi(m, :), thetaM);

            if alpha == 0
                localN = gcs.private.localZDiagFactor(cache.phi(n, :), cache.phi(n, :), thetaN);
            else
                localN = gcs.private.localSigmaRightFactor(cache.phi(n, :), cache.phi(n, :), alpha, thetaN);
            end

            if beta == 0
                localM = gcs.private.localZDiagFactor(cache.phi(m, :), cache.phi(m, :), thetaM);
            else
                localM = gcs.private.localSigmaLeftFactor(cache.phi(m, :), cache.phi(m, :), beta, thetaM);
            end

            slice(aIdx, bIdx) = total * (localN / baseN) * (localM / baseM);
        end
    end

    rowData(:, :, m - n) = slice;
end
end
