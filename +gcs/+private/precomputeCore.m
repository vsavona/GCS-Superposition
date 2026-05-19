function cache = precomputeCore(params)
gcs.private.assertValidParams(params);

N = numel(params.x);
phi = gcs.localPhi(params.x);
phaseQuarterPlus = exp(1i * params.M / 4);
phaseQuarterMinus = conj(phaseQuarterPlus);
phaseHalfPlus = phaseQuarterPlus .^ 2;
phaseHalfMinus = conj(phaseHalfPlus);
R = gcs.private.computeRotationMatrices(params.y);
yGenerators = zeros(N, 3, 3);
for n = 1:N
    yGenerators(n, :, :) = gcs.private.computeLocalYGenerators(params.y(n, :));
end

phiAlpha = complex(zeros(N, 2, N, 3));
for m = 1:N
    phiAlpha(:, :, m, 1) = gcs.applyOalpha(phi, params.M, m, 1);
    phiAlpha(:, :, m, 2) = gcs.applyOalpha(phi, params.M, m, -1);
    phiAlpha(:, :, m, 3) = phi;
end

cache = struct();
cache.N = N;
cache.params = params;
cache.phi = phi;
cache.c = phi(:, 1);
cache.s = phi(:, 2);
cache.c2 = abs(phi(:, 1)) .^ 2;
cache.s2 = abs(phi(:, 2)) .^ 2;
cache.zLocal = cache.c2 - cache.s2;
cache.yLocal = 2 * imag(conj(cache.c) .* cache.s);
cache.phaseQuarterPlus = phaseQuarterPlus;
cache.phaseQuarterMinus = phaseQuarterMinus;
cache.phaseHalfPlus = phaseHalfPlus;
cache.phaseHalfMinus = phaseHalfMinus;
cache.R = R;
cache.yGenerators = yGenerators;
cache.phiAlpha = phiAlpha;
end
