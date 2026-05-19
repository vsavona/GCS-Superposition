function [H, params] = gcsTestProblem(N, seed)
% Helper for unit tests.

rng(seed);
Wxx = randn(N);
Wyy = randn(N);
Wzz = randn(N);
Wxx = triu(Wxx, 1) + triu(Wxx, 1)';
Wyy = triu(Wyy, 1) + triu(Wyy, 1)';
Wzz = triu(Wzz, 1) + triu(Wzz, 1)';
hx = randn(N, 1);
hy = randn(N, 1);
hz = randn(N, 1);
H = gcs.makeHamiltonian(Wxx, Wyy, Wzz, hx, hy, hz);
params = gcs.initParams(N, 'Mode', 'smallRandom', 'Seed', seed + 100);
params.y = 0.25 * randn(N, 3);
end
