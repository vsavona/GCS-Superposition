function cache = computeSuperpositionRawTables(cache, H, opts)
if nargin < 3 || isempty(opts)
    opts = struct();
end

ns = cache.ns;
N = cache.N;

if nargin >= 2 && ~isempty(H)
    oneSites = unique(double(H.oneBody.site(:))).';
    twoPairs = unique(double([H.twoBody.site1(:), H.twoBody.site2(:)]), "rows").';
else
    oneSites = 1:N;
    [rr, cc] = find(triu(true(N), 1));
    twoPairs = [rr, cc].';
end

oneMask = false(1, N);
oneMask(oneSites) = true;
twoMask = false(N);
for pairIdx = 1:size(twoPairs, 2)
    n = twoPairs(1, pairIdx);
    m = twoPairs(2, pairIdx);
    if n > m
        tmp = n;
        n = m;
        m = tmp;
    end
    twoMask(n, m) = true;
end

if isfield(cache, "oneRaw") && isfield(cache, "twoRaw") ...
        && isfield(cache, "rawOneMask") && isfield(cache, "rawTwoMask") ...
        && all(cache.rawOneMask(oneMask)) && all(cache.rawTwoMask(twoMask), "all")
    return;
end

oneRaw = complex(zeros(ns, ns, N, 3));
twoRaw = complex(zeros(ns, ns, N, N, 3, 3));
useParallel = shouldUseParallel(opts, ns);

if useParallel
    parfor s = 1:ns
        [oneSlice, twoSlice] = computeRawSlicesForBraBranch(cache, s, oneSites, twoPairs);
        oneRaw(s, :, :, :) = reshape(oneSlice, [1, ns, N, 3]);
        twoRaw(s, :, :, :, :, :) = reshape(twoSlice, [1, ns, N, N, 3, 3]);
    end
else
    for s = 1:ns
        [oneSlice, twoSlice] = computeRawSlicesForBraBranch(cache, s, oneSites, twoPairs);
        oneRaw(s, :, :, :) = reshape(oneSlice, [1, ns, N, 3]);
        twoRaw(s, :, :, :, :, :) = reshape(twoSlice, [1, ns, N, N, 3, 3]);
    end
end

cache.oneRaw = oneRaw;
cache.twoRaw = twoRaw;
cache.rawOneMask = oneMask;
cache.rawTwoMask = twoMask;
end

function tf = shouldUseParallel(opts, ns)
if isfield(opts, "useParallel")
    requested = opts.useParallel;
elseif isfield(opts, "UseParallel")
    requested = opts.UseParallel;
else
    requested = false;
end
tf = logical(requested) && ns > 1 && gcs.private.isParallelAvailable();
end

function [oneSlice, twoSlice] = computeRawSlicesForBraBranch(cache, s, oneSites, twoPairs)
ns = cache.ns;
N = cache.N;
oneSlice = complex(zeros(ns, N, 3));
twoSlice = complex(zeros(ns, N, N, 3, 3));

braUp = reshape(cache.localSpinor(s, :, 1), [], 1);
braDown = reshape(cache.localSpinor(s, :, 2), [], 1);

for t = 1:ns
    ketUp = reshape(cache.localSpinor(t, :, 1), [], 1);
    ketDown = reshape(cache.localSpinor(t, :, 2), [], 1);

    A = conj(braUp) .* ketUp;
    B = conj(braDown) .* ketDown;
    overlap = A + B;
    plus = conj(braUp) .* ketDown;
    minus = conj(braDown) .* ketUp;
    z = A - B;

    for site = oneSites
        local = overlap;
        local(site) = plus(site);
        oneSlice(t, site, 1) = prod(local);

        local = overlap;
        local(site) = minus(site);
        oneSlice(t, site, 2) = prod(local);

        local = overlap;
        local(site) = z(site);
        oneSlice(t, site, 3) = prod(local);

        if N > 1
            local = A .* cache.phaseHalfPlus(:, site) + B .* cache.phaseHalfMinus(:, site);
            local(site) = plus(site);
            oneSlice(t, site, 1) = prod(local);

            local = A .* cache.phaseHalfMinus(:, site) + B .* cache.phaseHalfPlus(:, site);
            local(site) = minus(site);
            oneSlice(t, site, 2) = prod(local);
        end
    end

    for pairIdx = 1:size(twoPairs, 2)
        n = twoPairs(1, pairIdx);
        m = twoPairs(2, pairIdx);
        if n > m
            tmp = n;
            n = m;
            m = tmp;
        end
        for aIdx = 1:3
            alpha = gcs.private.alphaFromIndex(aIdx);
            for bIdx = 1:3
                beta = gcs.private.alphaFromIndex(bIdx);
                phasePair = phaseForAlpha(cache, alpha, n) .* phaseForAlpha(cache, beta, m);
                local = A .* phasePair + B .* conj(phasePair);
                tPhase = cache.params.M(n, m) / 2;

                phaseBeta = exp(1i * beta * tPhase);
                if alpha == 0
                    local(n) = A(n) * phaseBeta - B(n) * conj(phaseBeta);
                elseif alpha == 1
                    local(n) = plus(n) * conj(phaseBeta);
                else
                    local(n) = minus(n) * phaseBeta;
                end

                phaseAlpha = exp(1i * alpha * tPhase);
                if beta == 0
                    local(m) = A(m) * phaseAlpha - B(m) * conj(phaseAlpha);
                elseif beta == 1
                    local(m) = plus(m) * phaseAlpha;
                else
                    local(m) = minus(m) * conj(phaseAlpha);
                end

                twoSlice(t, n, m, aIdx, bIdx) = prod(local);
            end
        end
    end
end
end

function phase = phaseForAlpha(cache, alpha, site)
switch alpha
    case 1
        phase = cache.phaseHalfPlus(:, site);
    case -1
        phase = cache.phaseHalfMinus(:, site);
    otherwise
        phase = ones(cache.N, 1);
end
end
