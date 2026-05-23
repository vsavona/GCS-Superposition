function metric = superpositionQGT(params, opts)
%GCS.SUPERPOSITIONQGT Nonlinear Fubini-Study metric for superposition GCS.
%   Amplitude-amplitude and amplitude-nonlinear blocks are intentionally
%   excluded; amplitudes are optimized by H c = E S c.

if nargin < 2
    opts = struct();
end
opts = gcs.private.mergeOptions(struct( ...
    "Metric", "diag", ...
    "Damping", 0, ...
    "ReturnAs", "struct", ...
    "Cache", [], ...
    "useParallel", false), opts);

if isempty(opts.Cache)
    cache = gcs.private.precomputeSuperpositionCore(params);
else
    cache = opts.Cache;
end
cache = gcs.private.computeSuperpositionRawTables(cache, [], struct("useParallel", opts.useParallel));

descs = parameterDescriptors(cache);
P = numel(descs);
normVal = real(cache.params.c(:)' * cache.S * cache.params.c(:));
if normVal <= 0
    error("gcs:superpositionQGT:NonPositiveNorm", ...
        "The branch Gram norm c'*S*c must be positive.");
end

B = complex(zeros(P, 1));
for i = 1:P
    B(i) = tangentB(cache, descs(i));
end

metricMode = lower(string(opts.Metric));
A = complex(zeros(P));
preA = complex(zeros(P));
preMask = false(P);
if metricMode == "full"
    pairData = gcs.private.buildPairIndexData(cache.N);
    nShape = 2 * cache.ns * cache.N;
    nY = 3 * cache.N;
    shapeIdx = 1:nShape;
    yIdx = nShape + (1:nY);
    mIdx = nShape + nY + (1:size(pairData.pairs, 1));
    preA(shapeIdx, yIdx) = buildShapeYABlock(cache, opts.useParallel);
    preMask(shapeIdx, yIdx) = true;
    preA(yIdx, yIdx) = buildYYABlock(cache, opts.useParallel);
    preMask(yIdx, yIdx) = true;
    preA(shapeIdx, mIdx) = buildShapeMABlock(cache, pairData, opts.useParallel);
    preMask(shapeIdx, mIdx) = true;
    preA(yIdx, mIdx) = buildYMABlock(cache, pairData, opts.useParallel);
    preMask(yIdx, mIdx) = true;
    preA(mIdx, mIdx) = buildMMABlock(cache, pairData, opts.useParallel);
    preMask(mIdx, mIdx) = true;
end
switch metricMode
    case "full"
        activeBlocks = {1:P};
    case "diag"
        activeBlocks = num2cell((1:P).');
    case "blockdiag"
        groups = [descs.group].';
        uGroups = unique(groups).';
        activeBlocks = cell(numel(uGroups), 1);
        for k = 1:numel(uGroups)
            activeBlocks{k} = find(groups == uGroups(k));
        end
    otherwise
        error("gcs:superpositionQGT:UnknownMetric", ...
            "Unknown metric mode '%s'.", opts.Metric);
end

G = zeros(P);
for blockIdx = 1:numel(activeBlocks)
    idx = activeBlocks{blockIdx};
    for ii = 1:numel(idx)
        i = idx(ii);
        for jj = ii:numel(idx)
            j = idx(jj);
            if preMask(i, j)
                A(i, j) = preA(i, j);
            else
                A(i, j) = tangentA(cache, descs(i), descs(j));
            end
            if i ~= j
                A(j, i) = conj(A(i, j));
            end
            gij = 2 * real(A(i, j) / normVal - conj(B(i)) * B(j) / (normVal ^ 2));
            G(i, j) = gij;
            G(j, i) = gij;
        end
    end
end

if metricMode == "blockdiag"
    groups = [descs.group].';
    for group = unique(groups).'
        idx = find(groups == group);
        G(idx, idx) = 0.5 * (G(idx, idx) + G(idx, idx).');
    end
else
    G = 0.5 * (G + G.');
end

if metricMode == "diag"
    G = diag(diag(G));
elseif metricMode == "blockdiag"
    groups = [descs.group].';
    mask = false(P);
        for group = unique(groups).'
            idx = find(groups == group);
        mask(idx, idx) = true;
        end
    G(~mask) = 0;
end

metricStruct = struct();
metricStruct.Metric = metricMode;
metricStruct.Damping = opts.Damping;
metricStruct.matrix = sparse(G);
metricStruct.descriptors = descs;
metricStruct.B = B;
metricStruct.A = A;
metricStruct.solve = @(gradInput) solveMetric(metricStruct, gradInput, cache);

switch lower(string(opts.ReturnAs))
    case "struct"
        metric = metricStruct;
    case "matrix"
        metric = sparse(G + opts.Damping * eye(P));
    case "solver"
        metric = metricStruct.solve;
    otherwise
        error("gcs:superpositionQGT:UnknownReturnAs", ...
            "Unknown ReturnAs value '%s'.", opts.ReturnAs);
end
end

function descs = parameterDescriptors(cache)
ns = cache.ns;
N = cache.N;
nM = N * (N - 1) / 2;
P = 2 * ns * N + 3 * N + nM;
descs = repmat(struct("kind", "", "branch", 0, "site", 0, ...
    "component", 0, "p", 0, "q", 0, "group", 0), P, 1);

idx = 0;
for site = 1:N
    for branch = 1:ns
        idx = idx + 1;
        descs(idx) = struct("kind", "theta", "branch", branch, "site", site, ...
            "component", 0, "p", 0, "q", 0, "group", 1);
    end
end
for site = 1:N
    for branch = 1:ns
        idx = idx + 1;
        descs(idx) = struct("kind", "phi", "branch", branch, "site", site, ...
            "component", 0, "p", 0, "q", 0, "group", 1);
    end
end
for component = 1:3
    for site = 1:N
        idx = idx + 1;
        descs(idx) = struct("kind", "y", "branch", 0, "site", site, ...
            "component", component, "p", 0, "q", 0, "group", 2);
    end
end
pairs = gcs.private.buildPairIndexData(N).pairs;
for k = 1:size(pairs, 1)
    idx = idx + 1;
    descs(idx) = struct("kind", "M", "branch", 0, "site", 0, ...
        "component", 0, "p", pairs(k, 1), "q", pairs(k, 2), "group", 3);
end
end

function B = tangentB(cache, desc)
c = cache.params.c(:);
ns = cache.ns;
switch desc.kind
    case {"theta", "phi"}
        d = struct("site", desc.site, "kind", desc.kind);
        total = 0;
        for r = 1:ns
            total = total + conj(c(r)) * gcs.private.superpositionOverlap( ...
                cache, r, desc.branch, "KetDerivative", d);
        end
        B = c(desc.branch) * total;
    case "M"
        total = 0;
        for s = 1:ns
            for t = 1:ns
                total = total + conj(c(s)) * c(t) * gcs.private.superpositionOverlap( ...
                    cache, s, t, "KetZSites", [desc.p, desc.q]);
            end
        end
        B = (-1i / 4) * total;
    case "y"
        total = 0;
        for s = 1:ns
            for t = 1:ns
                total = total + conj(c(s)) * c(t) * localLRaw(cache, s, t, desc.site, desc.component);
            end
        end
        B = -1i * total;
end
end

function A = tangentA(cache, left, right)
if isShape(left) && isShape(right)
    A = shapeShapeA(cache, left, right);
elseif isShape(left) && right.kind == "M"
    A = shapeMA(cache, left, right);
elseif left.kind == "M" && isShape(right)
    A = conj(shapeMA(cache, right, left));
elseif left.kind == "M" && right.kind == "M"
    A = MMA(cache, left, right);
elseif left.kind == "y" && right.kind == "y"
    A = yyA(cache, left, right);
elseif left.kind == "y" && isShape(right)
    A = yShapeA(cache, left, right);
elseif isShape(left) && right.kind == "y"
    A = conj(yShapeA(cache, right, left));
elseif left.kind == "y" && right.kind == "M"
    A = yMA(cache, left, right);
elseif left.kind == "M" && right.kind == "y"
    A = conj(yMA(cache, right, left));
else
    error("gcs:superpositionQGT:UnsupportedBlock", ...
        "Unsupported tangent block %s/%s.", left.kind, right.kind);
end
end

function tf = isShape(desc)
tf = desc.kind == "theta" || desc.kind == "phi";
end

function tf = shouldUseParallel(useParallel, ns)
tf = logical(useParallel) && ns > 1 && gcs.private.isParallelAvailable();
end

function A = shapeShapeA(cache, left, right)
c = cache.params.c(:);
dLeft = struct("site", left.site, "kind", left.kind);
dRight = struct("site", right.site, "kind", right.kind);
A = conj(c(left.branch)) * c(right.branch) * gcs.private.superpositionOverlap( ...
    cache, left.branch, right.branch, "BraDerivative", dLeft, "KetDerivative", dRight);
end

function A = shapeMA(cache, shape, mDesc)
c = cache.params.c(:);
d = struct("site", shape.site, "kind", shape.kind);
total = 0;
for t = 1:cache.ns
    total = total + c(t) * gcs.private.superpositionOverlap( ...
        cache, shape.branch, t, "BraDerivative", d, "KetZSites", [mDesc.p, mDesc.q]);
end
A = (-1i / 4) * conj(c(shape.branch)) * total;
end

function A = MMA(cache, left, right)
c = cache.params.c(:);
total = 0;
for s = 1:cache.ns
    for t = 1:cache.ns
        total = total + conj(c(s)) * c(t) * gcs.private.superpositionOverlap( ...
            cache, s, t, "BraZSites", [left.p, left.q], "KetZSites", [right.p, right.q]);
    end
end
A = total / 16;
end

function A = yyA(cache, left, right)
c = cache.params.c(:);
total = 0;
for s = 1:cache.ns
    for t = 1:cache.ns
        total = total + conj(c(s)) * c(t) * localLL( ...
            cache, s, t, left.site, left.component, right.site, right.component);
    end
end
A = total;
end

function A = yShapeA(cache, yDesc, shape)
c = cache.params.c(:);
total = 0;
for r = 1:cache.ns
    total = total + conj(c(r)) * localLRawKetDerivative( ...
        cache, r, shape.branch, shape.site, shape.kind, yDesc.site, yDesc.component);
end
A = 1i * c(shape.branch) * total;
end

function A = yMA(cache, yDesc, mDesc)
c = cache.params.c(:);
total = 0;
for s = 1:cache.ns
    for t = 1:cache.ns
        total = total + conj(c(s)) * c(t) * localLRawKetZ( ...
            cache, s, t, [mDesc.p, mDesc.q], yDesc.site, yDesc.component);
    end
end
A = total / 4;
end

function block = buildShapeMABlock(cache, pairData, useParallel)
c = cache.params.c(:);
ns = cache.ns;
N = cache.N;
nPairs = size(pairData.pairs, 1);
block = complex(zeros(2 * ns * N, nPairs));

thetaSlices = complex(zeros(N, nPairs, ns));
phiSlices = complex(zeros(N, nPairs, ns));
if shouldUseParallel(useParallel, ns)
    parfor branch = 1:ns
        [thetaRows, phiRows] = shapeMRowsForBranch(cache, pairData, c, branch);
        thetaSlices(:, :, branch) = thetaRows;
        phiSlices(:, :, branch) = phiRows;
    end
else
    for branch = 1:ns
        [thetaRows, phiRows] = shapeMRowsForBranch(cache, pairData, c, branch);
        thetaSlices(:, :, branch) = thetaRows;
        phiSlices(:, :, branch) = phiRows;
    end
end

for branch = 1:ns
    for site = 1:N
        thetaRow = (site - 1) * ns + branch;
        phiRow = ns * N + thetaRow;
        block(thetaRow, :) = thetaSlices(site, :, branch);
        block(phiRow, :) = phiSlices(site, :, branch);
    end
end
end

function [thetaRows, phiRows] = shapeMRowsForBranch(cache, pairData, c, branch)
N = cache.N;
nPairs = size(pairData.pairs, 1);
thetaRows = complex(zeros(N, nPairs));
phiRows = complex(zeros(N, nPairs));
for ketBranch = 1:cache.ns
    weight = (-1i / 4) * conj(c(branch)) * c(ketBranch);
    if weight == 0
        continue;
    end
    thetaRows = thetaRows + weight * derivativeZPairOverlapRows(cache, branch, ketBranch, "theta", pairData);
    phiRows = phiRows + weight * derivativeZPairOverlapRows(cache, branch, ketBranch, "phi", pairData);
end
end

function block = buildShapeYABlock(cache, useParallel)
c = cache.params.c(:);
ns = cache.ns;
N = cache.N;
nY = 3 * N;
block = complex(zeros(2 * ns * N, nY));

thetaSlices = complex(zeros(N, nY, ns));
phiSlices = complex(zeros(N, nY, ns));
if shouldUseParallel(useParallel, ns)
    parfor branch = 1:ns
        [thetaRows, phiRows] = shapeYRowsForBranch(cache, c, branch);
        thetaSlices(:, :, branch) = thetaRows;
        phiSlices(:, :, branch) = phiRows;
    end
else
    for branch = 1:ns
        [thetaRows, phiRows] = shapeYRowsForBranch(cache, c, branch);
        thetaSlices(:, :, branch) = thetaRows;
        phiSlices(:, :, branch) = phiRows;
    end
end

for branch = 1:ns
    for site = 1:N
        thetaRow = (site - 1) * ns + branch;
        phiRow = ns * N + thetaRow;
        block(thetaRow, :) = thetaSlices(site, :, branch);
        block(phiRow, :) = phiSlices(site, :, branch);
    end
end
end

function [thetaRows, phiRows] = shapeYRowsForBranch(cache, c, branch)
N = cache.N;
nY = 3 * N;
thetaRows = complex(zeros(N, nY));
phiRows = complex(zeros(N, nY));
for ketBranch = 1:cache.ns
    weight = -1i * conj(c(branch)) * c(ketBranch);
    if weight == 0
        continue;
    end
    thetaRows = thetaRows + weight * derivativeYRows(cache, branch, ketBranch, "theta");
    phiRows = phiRows + weight * derivativeYRows(cache, branch, ketBranch, "phi");
end
end

function block = buildYYABlock(cache, useParallel)
c = cache.params.c(:);
N = cache.N;
ns = cache.ns;
blockSlices = complex(zeros(3 * N, 3 * N, ns));
if shouldUseParallel(useParallel, ns)
    parfor s = 1:ns
        blockSlices(:, :, s) = yyABlockForBranch(cache, c, s);
    end
else
    for s = 1:ns
        blockSlices(:, :, s) = yyABlockForBranch(cache, c, s);
    end
end
block = sum(blockSlices, 3);
end

function branchBlock = yyABlockForBranch(cache, c, s)
N = cache.N;
branchBlock = complex(zeros(3 * N));
for t = 1:cache.ns
    weight = conj(c(s)) * c(t);
    if weight == 0
        continue;
    end
    ketBlock = complex(zeros(3 * N));
    for n = 1:N
        genN = squeeze(cache.yGenerators(n, :, :));
        rowIdx = [n, N + n, 2 * N + n];
        for m = 1:N
            cartBlock = complex(zeros(3));
            for a = 1:3
                for b = 1:3
                    cartBlock(a, b) = twoCartesian(cache, s, t, n, a, m, b);
                end
            end
            genM = squeeze(cache.yGenerators(m, :, :));
            colIdx = [m, N + m, 2 * N + m];
            ketBlock(rowIdx, colIdx) = genN * cartBlock * genM.';
        end
    end
    branchBlock = branchBlock + weight * ketBlock;
end
end

function rows = derivativeYRows(cache, braBranch, ketBranch, kind)
N = cache.N;
rows = complex(zeros(N, 3 * N));
[A, B, P, Q, Ad, Bd, Pd, Qd] = braDerivativeFactors(cache, braBranch, ketBranch, kind);
for ySite = 1:N
    for component = 1:3
        col = ySite + (component - 1) * N;
        vals = complex(zeros(1, N));
        usedFallback = false;
        for cart = 1:3
            coeff = cache.yGenerators(ySite, component, cart);
            if abs(coeff) < 1e-14
                continue;
            end
            opIdx = gcs.private.opIndex(cart);
            for aIdx = 1:3
                raw = cache.oneRaw(braBranch, ketBranch, ySite, aIdx);
                prefactor = coeff * cache.R(ySite, opIdx, aIdx) * raw;
                if prefactor == 0
                    continue;
                end
                [oldLocal, newLocal] = oneLocalReplacement(cache, A, B, P, Q, Ad, Bd, Pd, Qd, ySite, aIdx);
                if any(abs(oldLocal) < 1e-12)
                    vals = derivativeYRowsFallback(cache, braBranch, ketBranch, kind, ySite, component);
                    usedFallback = true;
                    break;
                end
                vals = vals + (prefactor * (newLocal ./ oldLocal)).';
            end
            if usedFallback
                break;
            end
        end
        rows(:, col) = vals.';
    end
end
end

function vals = derivativeYRowsFallback(cache, braBranch, ketBranch, kind, ySite, component)
N = cache.N;
vals = complex(zeros(1, N));
phiKet = gcs.private.superpositionBranchState(cache, ketBranch);
for site = 1:N
    phiBra = gcs.private.superpositionDerivativeState(cache, braBranch, site, kind);
    val = 0;
    for cart = 1:3
        coeff = cache.yGenerators(ySite, component, cart);
        if abs(coeff) > 1e-14
            val = val + coeff * gcs.private.expectationOneCartesianGeneric( ...
                cache.core, phiBra, phiKet, ySite, cart);
        end
    end
    vals(site) = val;
end
end

function rows = derivativeZPairOverlapRows(cache, braBranch, ketBranch, kind, pairData)
N = cache.N;
nPairs = size(pairData.pairs, 1);
local = reshape(cache.localS(braBranch, ketBranch, :), [], 1);
if any(abs(local) < 1e-12)
    rows = derivativeZPairOverlapRowsFallback(cache, braBranch, ketBranch, kind, pairData);
    return;
end

braUp = reshape(cache.localSpinor(braBranch, :, 1), [], 1);
braDown = reshape(cache.localSpinor(braBranch, :, 2), [], 1);
ketUp = reshape(cache.localSpinor(ketBranch, :, 1), [], 1);
ketDown = reshape(cache.localSpinor(ketBranch, :, 2), [], 1);
switch lower(string(kind))
    case "theta"
        dUp = reshape(cache.dThetaSpinor(braBranch, :, 1), [], 1);
        dDown = reshape(cache.dThetaSpinor(braBranch, :, 2), [], 1);
    case "phi"
        dUp = reshape(cache.dPhiSpinor(braBranch, :, 1), [], 1);
        dDown = reshape(cache.dPhiSpinor(braBranch, :, 2), [], 1);
    otherwise
        error("gcs:superpositionQGT:UnknownDerivativeKind", ...
            "Derivative kind must be theta or phi.");
end

zRatio = (conj(braUp) .* ketUp - conj(braDown) .* ketDown) ./ local;
dRatio = (conj(dUp) .* ketUp + conj(dDown) .* ketDown) ./ local;
dZRatio = (conj(dUp) .* ketUp - conj(dDown) .* ketDown) ./ local;

rows = complex(zeros(N, nPairs));
base = cache.S(braBranch, ketBranch);
for idx = 1:nPairs
    p = pairData.pairs(idx, 1);
    q = pairData.pairs(idx, 2);
    col = base * dRatio * zRatio(p) * zRatio(q);
    col(p) = base * dZRatio(p) * zRatio(q);
    col(q) = base * dZRatio(q) * zRatio(p);
    rows(:, idx) = col;
end
end

function rows = derivativeZPairOverlapRowsFallback(cache, braBranch, ketBranch, kind, pairData)
N = cache.N;
nPairs = size(pairData.pairs, 1);
rows = complex(zeros(N, nPairs));
for site = 1:N
    desc = struct("site", site, "kind", kind);
    for idx = 1:nPairs
        rows(site, idx) = gcs.private.superpositionOverlap(cache, braBranch, ketBranch, ...
            "BraDerivative", desc, "KetZSites", pairData.pairs(idx, :));
    end
end
end

function block = buildMMABlock(cache, pairData, useParallel)
c = cache.params.c(:);
nPairs = size(pairData.pairs, 1);
ns = cache.ns;
blockSlices = complex(zeros(nPairs, nPairs, ns));
if shouldUseParallel(useParallel, ns)
    parfor s = 1:ns
        blockSlices(:, :, s) = mMABlockForBranch(cache, pairData, c, s);
    end
else
    for s = 1:ns
        blockSlices(:, :, s) = mMABlockForBranch(cache, pairData, c, s);
    end
end
block = sum(blockSlices, 3);
end

function branchBlock = mMABlockForBranch(cache, pairData, c, s)
nPairs = size(pairData.pairs, 1);
branchBlock = complex(zeros(nPairs));
for t = 1:cache.ns
    weight = conj(c(s)) * c(t) / 16;
    if weight == 0
        continue;
    end
    branchBlock = branchBlock + weight * zPairOverlapBlock(cache, s, t, pairData);
end
end

function block = zPairOverlapBlock(cache, braBranch, ketBranch, pairData)
N = cache.N;
nPairs = size(pairData.pairs, 1);
local = reshape(cache.localS(braBranch, ketBranch, :), [], 1);
if any(abs(local) < 1e-12)
    block = zPairOverlapBlockFallback(cache, braBranch, ketBranch, pairData);
    return;
end

braUp = reshape(cache.localSpinor(braBranch, :, 1), [], 1);
braDown = reshape(cache.localSpinor(braBranch, :, 2), [], 1);
ketUp = reshape(cache.localSpinor(ketBranch, :, 1), [], 1);
ketDown = reshape(cache.localSpinor(ketBranch, :, 2), [], 1);
zRatio = (conj(braUp) .* ketUp - conj(braDown) .* ketDown) ./ local;

pairRatio = zRatio(pairData.pairs(:, 1)) .* zRatio(pairData.pairs(:, 2));
block = cache.S(braBranch, ketBranch) * (pairRatio * pairRatio.');

for idx = 1:nPairs
    p = pairData.pairs(idx, 1);
    q = pairData.pairs(idx, 2);
    block(idx, idx) = cache.S(braBranch, ketBranch);
    for r = 1:N
        if r == p || r == q
            continue;
        end
        idxP = pairData.indexMap(min(p, r), max(p, r));
        idxQ = pairData.indexMap(min(q, r), max(q, r));
        block(idx, idxP) = cache.S(braBranch, ketBranch) * zRatio(q) * zRatio(r);
        block(idxP, idx) = block(idx, idxP);
        block(idx, idxQ) = cache.S(braBranch, ketBranch) * zRatio(p) * zRatio(r);
        block(idxQ, idx) = block(idx, idxQ);
    end
end
end

function block = zPairOverlapBlockFallback(cache, braBranch, ketBranch, pairData)
nPairs = size(pairData.pairs, 1);
block = complex(zeros(nPairs));
for i = 1:nPairs
    left = pairData.pairs(i, :);
    for j = i:nPairs
        right = pairData.pairs(j, :);
        val = gcs.private.superpositionOverlap(cache, braBranch, ketBranch, ...
            "BraZSites", left, "KetZSites", right);
        block(i, j) = val;
        block(j, i) = val;
    end
end
end

function block = buildYMABlock(cache, pairData, useParallel)
c = cache.params.c(:);
N = cache.N;
nPairs = size(pairData.pairs, 1);
ns = cache.ns;
blockSlices = complex(zeros(3 * N, nPairs, ns));
if shouldUseParallel(useParallel, ns)
    parfor s = 1:ns
        blockSlices(:, :, s) = yMABlockForBranch(cache, pairData, c, s);
    end
else
    for s = 1:ns
        blockSlices(:, :, s) = yMABlockForBranch(cache, pairData, c, s);
    end
end
block = sum(blockSlices, 3);
end

function branchBlock = yMABlockForBranch(cache, pairData, c, s)
N = cache.N;
nPairs = size(pairData.pairs, 1);
pairLinear = sub2ind([N, N], pairData.pairs(:, 1), pairData.pairs(:, 2));
branchBlock = complex(zeros(3 * N, nPairs));

for t = 1:cache.ns
    weight = conj(c(s)) * c(t);
    if weight == 0
        continue;
    end
    [A, B, P, Q] = branchFactors(cache, s, t);
    for site = 1:N
        for component = 1:3
            pairTable = complex(zeros(N));
            usedFallback = false;
            for cart = 1:3
                coeff = cache.yGenerators(site, component, cart);
                if abs(coeff) < 1e-14
                    continue;
                end
                opIdx = gcs.private.opIndex(cart);
                for aIdx = 1:3
                    raw = cache.oneRaw(s, t, site, aIdx);
                    prefactor = coeff * cache.R(site, opIdx, aIdx) * raw;
                    if prefactor == 0
                        continue;
                    end
                    [oldLocal, newLocal] = oneLocalKetZReplacement(cache, A, B, P, Q, site, aIdx);
                    if any(abs(oldLocal) < 1e-12)
                        pairTable = scalarYMRow(cache, s, t, site, component, pairData);
                        usedFallback = true;
                        break;
                    end
                    ratio = newLocal ./ oldLocal;
                    pairTable = pairTable + prefactor * (ratio * ratio.');
                end
                if usedFallback
                    break;
                end
            end
            row = site + (component - 1) * N;
            branchBlock(row, :) = branchBlock(row, :) + (weight / 4) * pairTable(pairLinear).';
        end
    end
end
end

function rowVals = scalarYMRow(cache, s, t, site, component, pairData)
nPairs = size(pairData.pairs, 1);
rowVals = complex(zeros(cache.N));
for idx = 1:nPairs
    p = pairData.pairs(idx, 1);
    q = pairData.pairs(idx, 2);
    val = localLRawKetZ(cache, s, t, [p, q], site, component);
    rowVals(p, q) = val;
    rowVals(q, p) = val;
end
end

function val = localLRaw(cache, braBranch, ketBranch, site, component)
val = 0;
for cart = 1:3
    coeff = cache.yGenerators(site, component, cart);
    if abs(coeff) > 1e-14
        val = val + coeff * oneCartesianRaw(cache, braBranch, ketBranch, site, cart);
    end
end
end

function val = localLL(cache, braBranch, ketBranch, site1, component1, site2, component2)
val = 0;
for a = 1:3
    ca = cache.yGenerators(site1, component1, a);
    if abs(ca) < 1e-14
        continue;
    end
    for b = 1:3
        cb = cache.yGenerators(site2, component2, b);
        if abs(cb) < 1e-14
            continue;
        end
        val = val + ca * cb * twoCartesian(cache, braBranch, ketBranch, site1, a, site2, b);
    end
end
end

function val = oneCartesianRaw(cache, braBranch, ketBranch, n, op)
opIdx = gcs.private.opIndex(op);
raw = reshape(cache.oneRaw(braBranch, ketBranch, n, :), 1, 3);
R = reshape(cache.R(n, opIdx, :), 1, 3);
val = sum(R .* raw);
end

function val = twoCartesian(cache, braBranch, ketBranch, n, op1, m, op2)
op1Idx = gcs.private.opIndex(op1);
op2Idx = gcs.private.opIndex(op2);
if n ~= m
    if n > m
        val = twoCartesian(cache, braBranch, ketBranch, m, op2Idx, n, op1Idx);
        return;
    end
    R1 = reshape(cache.R(n, op1Idx, :), 1, 3);
    R2 = reshape(cache.R(m, op2Idx, :), 1, 3);
    block = squeeze(cache.twoRaw(braBranch, ketBranch, n, m, :, :));
    val = R1 * block * R2.';
    return;
end

val = double(op1Idx == op2Idx) * cache.S(braBranch, ketBranch);
if op1Idx ~= op2Idx
    epsVal = gcs.private.leviCivita(op1Idx, op2Idx);
    if epsVal ~= 0
        other = 6 - op1Idx - op2Idx;
        val = val + 1i * epsVal * oneCartesianRaw(cache, braBranch, ketBranch, n, other);
    end
end
end

function val = localLRawKetDerivative(cache, braBranch, ketBranch, ketSite, kind, site, component)
val = 0;
for cart = 1:3
    coeff = cache.yGenerators(site, component, cart);
    if abs(coeff) > 1e-14
        val = val + coeff * oneCartesianRawKetDerivative( ...
            cache, braBranch, ketBranch, ketSite, kind, site, cart);
    end
end
end

function val = localLRawKetZ(cache, braBranch, ketBranch, zSites, site, component)
val = 0;
for cart = 1:3
    coeff = cache.yGenerators(site, component, cart);
    if abs(coeff) > 1e-14
        val = val + coeff * oneCartesianRawKetZ(cache, braBranch, ketBranch, zSites, site, cart);
    end
end
end

function val = oneCartesianRawKetDerivative(cache, braBranch, ketBranch, ketSite, kind, n, op)
opIdx = gcs.private.opIndex(op);
[A, B, P, Q, Ad, Bd, Pd, Qd] = ketDerivativeFactors(cache, braBranch, ketBranch, kind);
val = 0;
for aIdx = 1:3
    [oldLocal, newLocal] = oneLocalReplacement(cache, A, B, P, Q, Ad, Bd, Pd, Qd, n, aIdx);
    raw = cache.oneRaw(braBranch, ketBranch, n, aIdx);
    val = val + cache.R(n, opIdx, aIdx) * replaceOne(raw, oldLocal, newLocal, ketSite);
end
end

function val = oneCartesianRawKetZ(cache, braBranch, ketBranch, zSites, n, op)
opIdx = gcs.private.opIndex(op);
[A, B, P, Q] = branchFactors(cache, braBranch, ketBranch);
val = 0;
zSites = unique(zSites(:)).';
for aIdx = 1:3
    [oldLocal, newLocal] = oneLocalKetZReplacement(cache, A, B, P, Q, n, aIdx);
    raw = cache.oneRaw(braBranch, ketBranch, n, aIdx);
    term = raw;
    for site = zSites
        term = replaceOne(term, oldLocal, newLocal, site);
    end
    val = val + cache.R(n, opIdx, aIdx) * term;
end
end

function val = replaceOne(raw, oldLocal, newLocal, site)
tol = 1e-12;
if abs(oldLocal(site)) > tol
    val = raw * (newLocal(site) / oldLocal(site));
else
    local = oldLocal;
    local(site) = newLocal(site);
    val = prod(local);
end
end

function [oldLocal, newLocal] = oneLocalReplacement(cache, A, B, P, Q, Ad, Bd, Pd, Qd, n, alphaIdx)
switch alphaIdx
    case 1
        oldLocal = A .* cache.phaseHalfPlus(:, n) + B .* cache.phaseHalfMinus(:, n);
        newLocal = Ad .* cache.phaseHalfPlus(:, n) + Bd .* cache.phaseHalfMinus(:, n);
        oldLocal(n) = P(n);
        newLocal(n) = Pd(n);
    case 2
        oldLocal = A .* cache.phaseHalfMinus(:, n) + B .* cache.phaseHalfPlus(:, n);
        newLocal = Ad .* cache.phaseHalfMinus(:, n) + Bd .* cache.phaseHalfPlus(:, n);
        oldLocal(n) = Q(n);
        newLocal(n) = Qd(n);
    otherwise
        oldLocal = A + B;
        newLocal = Ad + Bd;
        oldLocal(n) = A(n) - B(n);
        newLocal(n) = Ad(n) - Bd(n);
end
end

function [oldLocal, newLocal] = oneLocalKetZReplacement(cache, A, B, P, Q, n, alphaIdx)
switch alphaIdx
    case 1
        oldLocal = A .* cache.phaseHalfPlus(:, n) + B .* cache.phaseHalfMinus(:, n);
        newLocal = A .* cache.phaseHalfPlus(:, n) - B .* cache.phaseHalfMinus(:, n);
        oldLocal(n) = P(n);
        newLocal(n) = -P(n);
    case 2
        oldLocal = A .* cache.phaseHalfMinus(:, n) + B .* cache.phaseHalfPlus(:, n);
        newLocal = A .* cache.phaseHalfMinus(:, n) - B .* cache.phaseHalfPlus(:, n);
        oldLocal(n) = Q(n);
        newLocal(n) = Q(n);
    otherwise
        oldLocal = A + B;
        newLocal = A - B;
        oldLocal(n) = A(n) - B(n);
        newLocal(n) = A(n) + B(n);
end
end

function [A, B, P, Q] = branchFactors(cache, braBranch, ketBranch)
braUp = reshape(cache.localSpinor(braBranch, :, 1), [], 1);
braDown = reshape(cache.localSpinor(braBranch, :, 2), [], 1);
ketUp = reshape(cache.localSpinor(ketBranch, :, 1), [], 1);
ketDown = reshape(cache.localSpinor(ketBranch, :, 2), [], 1);
A = conj(braUp) .* ketUp;
B = conj(braDown) .* ketDown;
P = conj(braUp) .* ketDown;
Q = conj(braDown) .* ketUp;
end

function [A, B, P, Q, Ad, Bd, Pd, Qd] = ketDerivativeFactors(cache, braBranch, ketBranch, kind)
[A, B, P, Q] = branchFactors(cache, braBranch, ketBranch);
braUp = reshape(cache.localSpinor(braBranch, :, 1), [], 1);
braDown = reshape(cache.localSpinor(braBranch, :, 2), [], 1);
switch lower(string(kind))
    case "theta"
        dKetUp = reshape(cache.dThetaSpinor(ketBranch, :, 1), [], 1);
        dKetDown = reshape(cache.dThetaSpinor(ketBranch, :, 2), [], 1);
    case "phi"
        dKetUp = reshape(cache.dPhiSpinor(ketBranch, :, 1), [], 1);
        dKetDown = reshape(cache.dPhiSpinor(ketBranch, :, 2), [], 1);
    otherwise
        error("gcs:superpositionQGT:UnknownDerivativeKind", ...
            "Derivative kind must be theta or phi.");
end
Ad = conj(braUp) .* dKetUp;
Bd = conj(braDown) .* dKetDown;
Pd = conj(braUp) .* dKetDown;
Qd = conj(braDown) .* dKetUp;
end

function [A, B, P, Q, Ad, Bd, Pd, Qd] = braDerivativeFactors(cache, braBranch, ketBranch, kind)
[A, B, P, Q] = branchFactors(cache, braBranch, ketBranch);
ketUp = reshape(cache.localSpinor(ketBranch, :, 1), [], 1);
ketDown = reshape(cache.localSpinor(ketBranch, :, 2), [], 1);
switch lower(string(kind))
    case "theta"
        dBraUp = reshape(cache.dThetaSpinor(braBranch, :, 1), [], 1);
        dBraDown = reshape(cache.dThetaSpinor(braBranch, :, 2), [], 1);
    case "phi"
        dBraUp = reshape(cache.dPhiSpinor(braBranch, :, 1), [], 1);
        dBraDown = reshape(cache.dPhiSpinor(braBranch, :, 2), [], 1);
    otherwise
        error("gcs:superpositionQGT:UnknownDerivativeKind", ...
            "Derivative kind must be theta or phi.");
end
Ad = conj(dBraUp) .* ketUp;
Bd = conj(dBraDown) .* ketDown;
Pd = conj(dBraUp) .* ketDown;
Qd = conj(dBraDown) .* ketUp;
end

function step = solveMetric(metricStruct, gradInput, cache)
gradVec = gcs.packSuperpositionParams(struct( ...
    "theta", gradInput.theta, ...
    "phi", gradInput.phi, ...
    "c", cache.params.c, ...
    "y", gradInput.y, ...
    "M", gradInput.M));
G = full(metricStruct.matrix) + metricStruct.Damping * eye(size(metricStruct.matrix, 1));
stepVec = -(G \ gradVec);
step = gcs.unpackSuperpositionParams(stepVec, cache.params);
step.c = zeros(size(cache.params.c));
end
