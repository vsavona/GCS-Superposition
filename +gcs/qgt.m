function metric = qgt(params, opts)
%GCS.QGT Diagonal, block-diagonal, or full Fubini-Study metric approximations.

if nargin < 2
    opts = struct();
end
opts = gcs.private.mergeOptions(gcs.private.defaultQGTOptions(), opts);
metricMode = lower(string(opts.Metric));
returnAs = lower(string(opts.ReturnAs));
solveMethod = normalizeSolveMethod(opts.SolveMethod);

if isempty(opts.Cache)
    cache = gcs.private.precomputeCore(params);
    cache = gcs.private.computeRawTables(cache, struct("UseParallel", opts.UseParallel));
else
    cache = opts.Cache;
    if ~isfield(cache, "twoRaw")
        cache = gcs.private.computeRawTables(cache, struct("UseParallel", opts.UseParallel));
    end
end

N = cache.N;
pairData = gcs.private.buildPairIndexData(N);
z = real(cache.zLocal);
yLoc = real(cache.yLocal);
useParallel = isfield(opts, "UseParallel") && logical(opts.UseParallel) ...
    && gcs.private.isParallelAvailable();

xBlock = 2 * diag(1 - yLoc .^ 2);

switch metricMode
    case "diag"
        xDiag = diag(xBlock);
        yDiag = zeros(3 * N, 1);
        for n = 1:N
            for c = 1:3
                idx = sub2ind([N, 3], n, c);
                gen = squeeze(cache.yGenerators(n, c, :)).';
                twoExp = 0;
                oneExp = 0;
                for a = 1:3
                    oneExp = oneExp + gen(a) * gcs.private.expectationOneCartesianFromCache(cache, n, a);
                    for b = 1:3
                        twoExp = twoExp + gen(a) * gen(b) * gcs.private.expectationTwoCartesianFromCache(cache, n, a, n, b);
                    end
                end
                yDiag(idx) = 2 * real(twoExp - oneExp * oneExp);
            end
        end

        MDiag = zeros(size(pairData.pairs, 1), 1);
        for idx = 1:size(pairData.pairs, 1)
            p = pairData.pairs(idx, 1);
            q = pairData.pairs(idx, 2);
            MDiag(idx) = 1 / 8 * (1 - z(p)^2 * z(q)^2);
        end

        metricStruct = struct( ...
            "Metric", metricMode, ...
            "Damping", opts.Damping, ...
            "SolveMethod", solveMethod, ...
            "pairs", pairData.pairs, ...
            "xDiag", xDiag, ...
            "yDiag", yDiag, ...
            "MDiag", MDiag);
        metricStruct.solve = @(gradInput) solveDiag(metricStruct, gradInput);

    case "blockdiag"
        yBlock = buildYBlock(cache, useParallel);
        MBlock = buildMBlock(z, pairData, useParallel);
        metricStruct = struct( ...
            "Metric", metricMode, ...
            "Damping", opts.Damping, ...
            "SolveMethod", solveMethod, ...
            "pairs", pairData.pairs, ...
            "xBlock", xBlock, ...
            "yBlock", yBlock, ...
            "MBlock", MBlock);
        metricStruct.solve = @(gradInput) solveBlockdiag(metricStruct, gradInput, N);

    case "full"
        yBlock = buildYBlock(cache, useParallel);
        MBlock = buildMBlock(z, pairData, useParallel);
        ySpherical = buildYSphericalCoefficients(cache);
        yOne = buildYOneFromSpherical(cache, ySpherical);
        yXBlock = buildYXBlock(cache, ySpherical, useParallel);
        yMBlock = buildYMBlock(cache, ySpherical, yOne, pairData, useParallel);
        metricStruct = struct( ...
            "Metric", metricMode, ...
            "Damping", opts.Damping, ...
            "SolveMethod", solveMethod, ...
            "pairs", pairData.pairs, ...
            "xBlock", xBlock, ...
            "yBlock", yBlock, ...
            "MBlock", MBlock, ...
            "yXBlock", yXBlock, ...
            "yMBlock", yMBlock);
        metricStruct.solve = @(gradInput) solveFull(metricStruct, gradInput, N);

    otherwise
        error("gcs:qgt:UnknownMetric", ...
            "Unknown metric approximation '%s'.", opts.Metric);
end

switch returnAs
    case "struct"
        metric = metricStruct;
    case "matrix"
        switch metricMode
            case "diag"
                diagVec = [metricStruct.xDiag; metricStruct.yDiag; metricStruct.MDiag] + opts.Damping;
                metric = spdiags(diagVec, 0, numel(diagVec), numel(diagVec));
            case "blockdiag"
                metric = blkdiag( ...
                    sparse(metricStruct.xBlock + opts.Damping * eye(size(metricStruct.xBlock))), ...
                    sparse(metricStruct.yBlock + opts.Damping * eye(size(metricStruct.yBlock))), ...
                    metricStruct.MBlock + opts.Damping * speye(size(metricStruct.MBlock)));
            case "full"
                metric = assembleFullMetric(metricStruct, N, opts.Damping);
        end
    case "solver"
        metric = metricStruct.solve;
    otherwise
        error("gcs:qgt:UnknownReturnAs", ...
            "Unknown ReturnAs value '%s'.", opts.ReturnAs);
end
end

function solveMethod = normalizeSolveMethod(value)
solveMethod = lower(string(value));
if solveMethod ~= "regularized" && solveMethod ~= "pinv"
    error("gcs:qgt:UnknownSolveMethod", ...
        "Unknown SolveMethod '%s'. Use 'regularized' or 'pinv'.", char(string(value)));
end
end

function yBlock = buildYBlock(cache, useParallel)
N = cache.N;
nRows = 3 * N;
yBlock = zeros(nRows, nRows);

oneCart = zeros(N, 3);
for n = 1:N
    for a = 1:3
        oneCart(n, a) = gcs.private.expectationOneCartesianFromCache(cache, n, a);
    end
end

oneGen = zeros(N, 3);
for n = 1:N
    for c = 1:3
        gen = squeeze(cache.yGenerators(n, c, :)).';
        oneGen(n, c) = gen * oneCart(n, :).';
    end
end

rowBlocks = cell(N, 1);

if useParallel && N > 2
    parfor n = 1:N
        rowBlocks{n} = buildYBlockSiteRows(cache, oneGen, n);
    end
else
    for n = 1:N
        rowBlocks{n} = buildYBlockSiteRows(cache, oneGen, n);
    end
end

for n = 1:N
    yBlock([n, N + n, 2 * N + n], :) = rowBlocks{n};
end
end

function rowVals = buildYBlockSiteRows(cache, oneGen, n)
N = cache.N;
rowVals = zeros(3, 3 * N);

genNBlock = squeeze(cache.yGenerators(n, :, :));
oneNBlock = oneGen(n, :).';

for m = 1:N
    cartBlock = zeros(3, 3);
    for a = 1:3
        for b = 1:3
            cartBlock(a, b) = gcs.private.expectationTwoCartesianFromCache(cache, n, a, m, b);
        end
    end

    genMBlock = squeeze(cache.yGenerators(m, :, :));
    oneMBlock = oneGen(m, :).';
    ySiteBlock = 2 * real(genNBlock * cartBlock * genMBlock.' - oneNBlock * oneMBlock.');
    rowVals(:, [m, N + m, 2 * N + m]) = ySiteBlock;
end
end

function ySpherical = buildYSphericalCoefficients(cache)
N = cache.N;
ySpherical = complex(zeros(N, 3, 3));
for n = 1:N
    for c = 1:3
        coeff = complex(zeros(1, 3));
        for a = 1:3
            coeff = coeff + cache.yGenerators(n, c, a) * reshape(cache.R(n, a, :), 1, 3);
        end
        ySpherical(n, c, :) = coeff;
    end
end
end

function yOne = buildYOneFromSpherical(cache, ySpherical)
N = cache.N;
yOne = complex(zeros(N, 3));
for n = 1:N
    localCoeff = reshape(ySpherical(n, :, :), 3, 3);
    yOne(n, :) = localCoeff * cache.oneRaw(n, :).';
end
end

function yXBlock = buildYXBlock(cache, ySpherical, useParallel)
N = cache.N;
rowBlocks = cell(N, 1);

if useParallel && N > 2
    parfor m = 1:N
        rowBlocks{m} = buildYXBlockSiteRows(cache, ySpherical, m);
    end
else
    for m = 1:N
        rowBlocks{m} = buildYXBlockSiteRows(cache, ySpherical, m);
    end
end

yXBlock = zeros(3 * N, N);
for m = 1:N
    yXBlock([m, N + m, 2 * N + m], :) = rowBlocks{m};
end
yXBlock = sparse(yXBlock);
end

function rowVals = buildYXBlockSiteRows(cache, ySpherical, m)
N = cache.N;
localCoeff = reshape(ySpherical(m, :, :), 3, 3);
B = complex(zeros(3, N));

for alphaIdx = 1:3
    alpha = gcs.private.alphaFromIndex(alphaIdx);
    factors = localDVector(cache, m, alpha);
    total = prod(factors);
    sigmaAlpha = localSigmaExpectation(cache, m, alphaIdx);

    for n = 1:N
        if n == m
            B(alphaIdx, n) = localSigmaYExpectation(cache, m, alphaIdx) * total;
        else
            remote = productExcludingSites(factors, total, n);
            B(alphaIdx, n) = sigmaAlpha * localDYSite(cache, n, m, alpha) * remote;
        end
    end
end

rowVals = 2 * real(localCoeff * B);
end

function yMBlock = buildYMBlock(cache, ySpherical, yOne, pairData, useParallel)
N = cache.N;
rowBlocks = cell(N, 1);

if useParallel && N > 2
    parfor m = 1:N
        rowBlocks{m} = buildYMBlockSiteRows(cache, ySpherical, yOne, pairData, m);
    end
else
    for m = 1:N
        rowBlocks{m} = buildYMBlockSiteRows(cache, ySpherical, yOne, pairData, m);
    end
end

Npairs = size(pairData.pairs, 1);
yMBlock = zeros(3 * N, Npairs);
for m = 1:N
    yMBlock([m, N + m, 2 * N + m], :) = rowBlocks{m};
end
yMBlock = sparse(yMBlock);
end

function rowVals = buildYMBlockSiteRows(cache, ySpherical, yOne, pairData, m)
Npairs = size(pairData.pairs, 1);
localCoeff = reshape(ySpherical(m, :, :), 3, 3);
C = complex(zeros(3, Npairs));

for alphaIdx = 1:3
    alpha = gcs.private.alphaFromIndex(alphaIdx);
    factors = localDVector(cache, m, alpha);
    zFactors = localDZVector(cache, m, alpha);
    total = prod(factors);
    sigmaAlpha = localSigmaExpectation(cache, m, alphaIdx);
    sigmaAlphaZ = localSigmaZExpectation(cache, m, alphaIdx);

    for idx = 1:Npairs
        p = pairData.pairs(idx, 1);
        q = pairData.pairs(idx, 2);

        if m == p
            remote = productExcludingSites(factors, total, q);
            C(alphaIdx, idx) = sigmaAlphaZ * zFactors(q) * remote;
        elseif m == q
            remote = productExcludingSites(factors, total, p);
            C(alphaIdx, idx) = sigmaAlphaZ * zFactors(p) * remote;
        else
            remote = productExcludingSites(factors, total, [p, q]);
            C(alphaIdx, idx) = sigmaAlpha * zFactors(p) * zFactors(q) * remote;
        end
    end
end

zPairs = cache.zLocal(pairData.pairs(:, 1)) .* cache.zLocal(pairData.pairs(:, 2));
rawRows = localCoeff * C;
projectionRows = yOne(m, :).' * zPairs.';
rowVals = 0.5 * real(rawRows - projectionRows);
end

function factors = localDVector(cache, m, alpha)
phase = phaseForAlpha(cache, m, alpha);
factors = cache.c2 .* phase + cache.s2 .* conj(phase);
end

function factors = localDZVector(cache, m, alpha)
phase = phaseForAlpha(cache, m, alpha);
factors = cache.c2 .* phase - cache.s2 .* conj(phase);
end

function phase = phaseForAlpha(cache, m, alpha)
switch alpha
    case 1
        phase = cache.phaseHalfPlus(:, m);
    case -1
        phase = cache.phaseHalfMinus(:, m);
    otherwise
        phase = ones(cache.N, 1);
end
end

function val = productExcludingSites(factors, total, sites)
tol = 1e-12;
sites = unique(sites(:));
den = prod(factors(sites));
if all(abs(factors(sites)) > tol)
    val = total / den;
else
    keep = true(numel(factors), 1);
    keep(sites) = false;
    val = prod(factors(keep));
end
end

function val = localSigmaExpectation(cache, site, alphaIdx)
switch alphaIdx
    case 1
        val = cache.c(site) * cache.s(site);
    case 2
        val = cache.c(site) * cache.s(site);
    otherwise
        val = cache.zLocal(site);
end
end

function val = localSigmaYExpectation(cache, site, alphaIdx)
sin2x = 2 * real(conj(cache.c(site)) * cache.s(site));
switch alphaIdx
    case 1
        val = 1i * cache.c2(site);
    case 2
        val = -1i * cache.s2(site);
    otherwise
        val = -1i * sin2x;
end
end

function val = localSigmaZExpectation(cache, site, alphaIdx)
sin2x = 2 * real(conj(cache.c(site)) * cache.s(site));
switch alphaIdx
    case 1
        val = -0.5 * sin2x;
    case 2
        val = 0.5 * sin2x;
    otherwise
        val = 1;
end
end

function val = localDYSite(cache, site, m, alpha)
if alpha == 0
    val = 0;
else
    sin2x = 2 * real(conj(cache.c(site)) * cache.s(site));
    val = sin2x * sin(alpha * cache.params.M(site, m) / 2);
end
end

function MBlock = buildMBlock(z, pairData, useParallel)
Npairs = size(pairData.pairs, 1);
rowCells = cell(Npairs, 1);
colCells = cell(Npairs, 1);
valCells = cell(Npairs, 1);

if useParallel && Npairs > 10
    parfor idx = 1:Npairs
        [rowCells{idx}, colCells{idx}, valCells{idx}] = buildMBlockEntriesForPair(z, pairData, idx);
    end
else
    for idx = 1:Npairs
        [rowCells{idx}, colCells{idx}, valCells{idx}] = buildMBlockEntriesForPair(z, pairData, idx);
    end
end

rows = vertcat(rowCells{:});
cols = vertcat(colCells{:});
vals = vertcat(valCells{:});

MBlock = sparse([rows; cols], [cols; rows], [vals; vals], Npairs, Npairs);
MBlock = spdiags(diag(MBlock) / 2, 0, MBlock);
end

function [rows, cols, vals] = buildMBlockEntriesForPair(z, pairData, idx)
N = size(pairData.indexMap, 1);
p = pairData.pairs(idx, 1);
q = pairData.pairs(idx, 2);

maxEntries = 1 + 2 * (N - 2);
rows = zeros(maxEntries, 1);
cols = zeros(maxEntries, 1);
vals = zeros(maxEntries, 1);
count = 1;

rows(count) = idx;
cols(count) = idx;
vals(count) = 1 / 8 * (1 - z(p)^2 * z(q)^2);

for r = 1:N
    if r == p || r == q
        continue;
    end

    idxP = pairData.indexMap(min(p, r), max(p, r));
    if idxP > idx
        count = count + 1;
        rows(count) = idx;
        cols(count) = idxP;
        vals(count) = 1 / 8 * z(q) * z(pairData.pairs(idxP, 1) + pairData.pairs(idxP, 2) - p) * (1 - z(p)^2);
    end

    idxQ = pairData.indexMap(min(q, r), max(q, r));
    if idxQ > idx
        count = count + 1;
        rows(count) = idx;
        cols(count) = idxQ;
        vals(count) = 1 / 8 * z(p) * z(pairData.pairs(idxQ, 1) + pairData.pairs(idxQ, 2) - q) * (1 - z(q)^2);
    end
end

rows = rows(1:count);
cols = cols(1:count);
vals = vals(1:count);
end

function step = solveDiag(metricStruct, gradInput)
if isstruct(gradInput)
    gradVec = [gradInput.x(:); gradInput.y(:); gcs.private.packUpperTriangle(gradInput.M, numel(gradInput.x))];
    diagVec = [metricStruct.xDiag; metricStruct.yDiag; metricStruct.MDiag];
    if metricStruct.SolveMethod == "pinv"
        stepVec = -pinv(diag(diagVec)) * gradVec;
    else
        stepVec = -gradVec ./ (diagVec + metricStruct.Damping);
    end
    step = gcs.unpackParams(stepVec, numel(gradInput.x));
    step.M = gcs.private.enforceSymmetricZeroDiag(step.M);
else
    diagVec = [metricStruct.xDiag; metricStruct.yDiag; metricStruct.MDiag];
    if metricStruct.SolveMethod == "pinv"
        step = -pinv(diag(diagVec)) * gradInput(:);
    else
        step = -gradInput(:) ./ (diagVec + metricStruct.Damping);
    end
end
end

function step = solveBlockdiag(metricStruct, gradInput, N)
if metricStruct.SolveMethod == "pinv"
    xMat = metricStruct.xBlock;
    yMat = metricStruct.yBlock;
    MMat = metricStruct.MBlock;
else
    xMat = metricStruct.xBlock + metricStruct.Damping * eye(size(metricStruct.xBlock));
    yMat = metricStruct.yBlock + metricStruct.Damping * eye(size(metricStruct.yBlock));
    MMat = metricStruct.MBlock + metricStruct.Damping * speye(size(metricStruct.MBlock));
end

if isstruct(gradInput)
    gM = gcs.private.packUpperTriangle(gradInput.M, N);
    stepX = solveMetricSystem(xMat, gradInput.x(:), metricStruct.SolveMethod);
    stepY = solveMetricSystem(yMat, gradInput.y(:), metricStruct.SolveMethod);
    stepM = solveMetricSystem(MMat, gM, metricStruct.SolveMethod);
    step = struct("x", stepX, "y", reshape(stepY, [N, 3]), "M", gcs.private.unpackUpperTriangle(stepM, N));
    step.M = gcs.private.enforceSymmetricZeroDiag(step.M);
else
    xCount = N;
    yCount = 3 * N;
    g = gradInput(:);
    stepX = solveMetricSystem(xMat, g(1:xCount), metricStruct.SolveMethod);
    stepY = solveMetricSystem(yMat, g(xCount + (1:yCount)), metricStruct.SolveMethod);
    stepM = solveMetricSystem(MMat, g((xCount + yCount + 1):end), metricStruct.SolveMethod);
    step = [stepX; stepY; stepM];
end
end

function metric = assembleFullMetric(metricStruct, N, damping)
nY = 3 * N;
nM = size(metricStruct.MBlock, 1);
total = N + nY + nM;
metric = spalloc(total, total, ...
    nnz(sparse(metricStruct.xBlock)) + nnz(sparse(metricStruct.yBlock)) + nnz(metricStruct.MBlock) + ...
    2 * nnz(metricStruct.yXBlock) + 2 * nnz(metricStruct.yMBlock) + total);

xIdx = 1:N;
yIdx = N + (1:nY);
mIdx = N + nY + (1:nM);

metric(xIdx, xIdx) = sparse(metricStruct.xBlock) + damping * speye(N);
metric(yIdx, yIdx) = sparse(metricStruct.yBlock) + damping * speye(nY);
metric(mIdx, mIdx) = metricStruct.MBlock + damping * speye(nM);
metric(yIdx, xIdx) = metricStruct.yXBlock;
metric(xIdx, yIdx) = metricStruct.yXBlock.';
metric(yIdx, mIdx) = metricStruct.yMBlock;
metric(mIdx, yIdx) = metricStruct.yMBlock.';
end

function step = solveFull(metricStruct, gradInput, N)
if metricStruct.SolveMethod == "pinv"
    fullMetric = assembleFullMetric(metricStruct, N, 0);
else
    fullMetric = assembleFullMetric(metricStruct, N, metricStruct.Damping);
end

if isstruct(gradInput)
    gradVec = [gradInput.x(:); gradInput.y(:); gcs.private.packUpperTriangle(gradInput.M, N)];
    stepVec = solveMetricSystem(fullMetric, gradVec, metricStruct.SolveMethod);
    step = gcs.unpackParams(stepVec, N);
    step.M = gcs.private.enforceSymmetricZeroDiag(step.M);
else
    step = solveMetricSystem(fullMetric, gradInput(:), metricStruct.SolveMethod);
end
end

function stepVec = solveMetricSystem(metric, gradVec, solveMethod)
if solveMethod == "pinv"
    stepVec = -pinv(full(metric)) * gradVec;
else
    stepVec = -(metric \ gradVec);
end
end
