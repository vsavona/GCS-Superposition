function G = gcsExactMetric(params, h)
if nargin < 2
    h = 1e-7;
end

N = numel(params.x);
theta = gcs.packParams(params);
psi = gcs.buildExactState(params);
dimP = numel(theta);
tan = zeros(numel(psi), dimP);

for k = 1:dimP
    tp = theta;
    tm = theta;
    tp(k) = tp(k) + h;
    tm(k) = tm(k) - h;
    psiP = gcs.buildExactState(gcs.unpackParams(tp, N));
    psiM = gcs.buildExactState(gcs.unpackParams(tm, N));
    tan(:, k) = (psiP - psiM) / (2 * h);
end

G = zeros(dimP, dimP);
for a = 1:dimP
    for b = 1:dimP
        G(a, b) = 2 * real(tan(:, a)' * tan(:, b) - (tan(:, a)' * psi) * (psi' * tan(:, b)));
    end
end
end
