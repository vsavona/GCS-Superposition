function cache = precomputeSuperpositionCore(params)
gcs.private.assertValidSuperpositionParams(params);

[ns, N] = size(params.theta);
theta = params.theta;
phase = exp(1i * params.phi);

localSpinor = complex(zeros(ns, N, 2));
localSpinor(:, :, 1) = cos(theta);
localSpinor(:, :, 2) = phase .* sin(theta);

dThetaSpinor = complex(zeros(ns, N, 2));
dThetaSpinor(:, :, 1) = -sin(theta);
dThetaSpinor(:, :, 2) = phase .* cos(theta);

dPhiSpinor = complex(zeros(ns, N, 2));
dPhiSpinor(:, :, 2) = 1i * phase .* sin(theta);

localS = complex(zeros(ns, ns, N));
for s = 1:ns
    bra = squeeze(localSpinor(s, :, :));
    for t = s:ns
        ket = squeeze(localSpinor(t, :, :));
        vals = sum(conj(bra) .* ket, 2);
        localS(s, t, :) = vals;
        if s ~= t
            localS(t, s, :) = conj(vals);
        end
    end
end

S = complex(zeros(ns));
for s = 1:ns
    for t = s:ns
        val = prod(reshape(localS(s, t, :), [], 1));
        S(s, t) = val;
        S(t, s) = conj(val);
    end
end

% Keep both quarter- and half-phase tables. The active evaluator inherits the
% legacy package convention V' sigma_alpha V -> remote exp(i alpha M Z / 2).
phaseQuarterPlus = exp(1i * params.M / 4);
phaseQuarterMinus = conj(phaseQuarterPlus);
phaseHalfPlus = phaseQuarterPlus .^ 2;
phaseHalfMinus = conj(phaseHalfPlus);
R = gcs.private.computeRotationMatrices(params.y);
yGenerators = zeros(N, 3, 3);
for n = 1:N
    yGenerators(n, :, :) = gcs.private.computeLocalYGenerators(params.y(n, :));
end

core = struct();
core.N = N;
core.params = struct("M", params.M);
core.R = R;

cache = struct();
cache.N = N;
cache.ns = ns;
cache.params = params;
cache.localSpinor = localSpinor;
cache.dThetaSpinor = dThetaSpinor;
cache.dPhiSpinor = dPhiSpinor;
cache.localS = localS;
cache.S = S;
cache.phaseQuarterPlus = phaseQuarterPlus;
cache.phaseQuarterMinus = phaseQuarterMinus;
cache.phaseHalfPlus = phaseHalfPlus;
cache.phaseHalfMinus = phaseHalfMinus;
cache.R = R;
cache.yGenerators = yGenerators;
cache.core = core;
end
