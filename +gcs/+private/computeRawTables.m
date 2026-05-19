function cache = computeRawTables(cache, opts)
if isfield(cache, "oneRaw") && isfield(cache, "twoRaw")
    return;
end

if nargin < 2 || isempty(opts)
    opts = gcs.private.defaultEnergyOptions();
end

N = cache.N;
oneRaw = complex(zeros(N, 3));

Gplus = cache.c2 .* cache.phaseHalfPlus + cache.s2 .* cache.phaseHalfMinus;
Gminus = conj(Gplus);
sigmaLocal = cache.c .* cache.s;

oneRaw(:, 1) = sigmaLocal .* prod(Gplus, 1).';
oneRaw(:, 2) = sigmaLocal .* prod(Gminus, 1).';
oneRaw(:, 3) = cache.zLocal;

twoRaw = complex(zeros(N, N, 3, 3));

useParallel = isfield(opts, "UseParallel") && logical(opts.UseParallel) ...
    && gcs.private.isParallelAvailable();

if useParallel && N > 10
    rowsCell = cell(N - 1, 1);
    parfor n = 1:(N - 1)
        rowsCell{n} = gcs.private.computeRawRowsForSite(cache, n);
    end
    for n = 1:(N - 1)
        rowData = rowsCell{n};
        for m = (n + 1):N
            slice = rowData(:, :, m - n);
            twoRaw(n, m, :, :) = slice;
            twoRaw(m, n, :, :) = slice.';
        end
    end
else
    for n = 1:(N - 1)
        rowData = gcs.private.computeRawRowsForSite(cache, n);
        for m = (n + 1):N
            slice = rowData(:, :, m - n);
            twoRaw(n, m, :, :) = slice;
            twoRaw(m, n, :, :) = slice.';
        end
    end
end

cache.oneRaw = oneRaw;
cache.twoRaw = twoRaw;
end
