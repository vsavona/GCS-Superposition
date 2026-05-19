function termData = prepareGradientTermData(H, cache)
% Precompute numeric term arrays used by the optimized gradient backend.

N = cache.N;

termData = struct();

termData.oneSite = double(H.oneBody.site(:));
termData.oneOp = double(H.oneBody.op(:));
termData.oneCoeff = H.oneBody.coeff(:);
nOne = numel(termData.oneSite);
termData.oneWeighted = complex(zeros(nOne, 3));

if nOne > 0
    siteOpIdx = sub2ind([N, 3], termData.oneSite, termData.oneOp);
    for aIdx = 1:3
        Rslice = cache.R(:, :, aIdx);
        rawSlice = cache.oneRaw(:, aIdx);
        termData.oneWeighted(:, aIdx) = termData.oneCoeff ...
            .* rawSlice(termData.oneSite) ...
            .* Rslice(siteOpIdx);
    end
end

termData.twoSite1 = double(H.twoBody.site1(:));
termData.twoSite2 = double(H.twoBody.site2(:));
termData.twoOp1 = double(H.twoBody.op1(:));
termData.twoOp2 = double(H.twoBody.op2(:));
termData.twoCoeff = H.twoBody.coeff(:);
nTwo = numel(termData.twoSite1);
termData.twoWeighted = complex(zeros(nTwo, 3, 3));
termData.twoT = zeros(nTwo, 1);

if nTwo > 0
    pairIdx = sub2ind([N, N], termData.twoSite1, termData.twoSite2);
    op1Idx = sub2ind([N, 3], termData.twoSite1, termData.twoOp1);
    op2Idx = sub2ind([N, 3], termData.twoSite2, termData.twoOp2);
    termData.twoT = cache.params.M(pairIdx) / 2;

    for aIdx = 1:3
        R1 = cache.R(:, :, aIdx);
        for bIdx = 1:3
            R2 = cache.R(:, :, bIdx);
            rawSlice = cache.twoRaw(:, :, aIdx, bIdx);
            termData.twoWeighted(:, aIdx, bIdx) = termData.twoCoeff ...
                .* rawSlice(pairIdx) ...
                .* R1(op1Idx) ...
                .* R2(op2Idx);
        end
    end
end

if nOne > 0
    termData.oneIdxBySite = accumarray( ...
        termData.oneSite, ...
        reshape(1:nOne, [], 1), ...
        [N, 1], ...
        @(x) {x}, ...
        {zeros(0, 1)});
else
    termData.oneIdxBySite = repmat({zeros(0, 1)}, N, 1);
end

if nTwo > 0
    siteInc = [termData.twoSite1; termData.twoSite2];
    idxInc = [(1:nTwo).'; (1:nTwo).'];
    termData.twoIdxBySite = accumarray( ...
        siteInc, ...
        idxInc, ...
        [N, 1], ...
        @(x) {x}, ...
        {zeros(0, 1)});
else
    termData.twoIdxBySite = repmat({zeros(0, 1)}, N, 1);
end
end
