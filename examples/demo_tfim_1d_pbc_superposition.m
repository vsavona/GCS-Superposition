addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(5);
N = 16;
ns = 16;
J = 1;
h = 0.5;

W_xx = zeros(N);
W_yy = zeros(N);
W_zz = zeros(N);

for n = 1:(N - 1)
    W_zz(n, n + 1) = J;
end
W_zz(1, N) = J;

h_x = h * ones(N, 1);
h_y = zeros(N, 1);
h_z = zeros(N, 1);

H = gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z);

theta0 = -pi / 4 * ones(ns, N) + 0.01 * randn(ns, N);
phi0 = 0.01 * randn(ns, N);
y0 = 0.001 * randn(N, 3);
M0 = 0.001 * triu(randn(N), 1);
M0 = M0 + M0.';
c0 = ones(ns, 1) / sqrt(ns);

% params0 = result.params;
params0 = gcs.initSuperpositionParams(N, ns, ...
    "Theta", theta0, ...
    "Phi", phi0, ...
    "c", c0, ...
    "y", y0, ...
    "M", M0);

% Start from the optimal amplitudes for the initial nonlinear parameters.
[Hbranch0, S0] = gcs.superpositionMatrices(params0, H);
params0.c = gcs.solveSuperpositionAmplitudes(Hbranch0, S0);

% ks = [0.1.*ones(1,10),0.01.*ones(1,10),0.001.*ones(1,10),0.0001.*ones(1,10)];
result = gcs.optimizeSuperposition(H, params0, struct( ...
    "nOuter", 80, ...
    "nNG", 5, ...
    "eta", 0.1, ...
    "metricMode", "full", ...
    "metricRegularization", 1e-6, ...
    "gramTolerance", 1e-10, ...
    "lineSearch", true, ...
    "barrierKappa", 1e-5, ...
    "barrierSchedule", [], ...
    "hotStop", true, ...
    "hotStopKey", "q", ...
    "verbose", true));

initialEnergy = gcs.superpositionEnergy(params0, H);
fprintf('Number of branches       : %d\n', ns);
fprintf('Initial SGCS energy      : %.12f\n', initialEnergy);
fprintf('Optimized SGCS energy    : %.12f\n', result.energy);

haveExactGround = false;
if N <= 16
    Hfull = gcs.exactHamiltonian(H);
    exactGround = eigs(Hfull, 1, 'sr');
    haveExactGround = true;
    fprintf('Exact ground energy      : %.12f\n', exactGround);
    fprintf('Energy error             : %.3e\n', result.energy - exactGround);
end

figure('Color', 'w');
if haveExactGround
    semilogy(result.history.outer, result.history.energy - exactGround, 'LineWidth', 1.5);
    ylabel('Energy error');
else
    plot(result.history.outer, result.history.energy, 'LineWidth', 1.5);
    ylabel('Energy');
end
xlabel('Outer iteration');
title(sprintf('Superposition GCS 1D TFIM PBC (N=%d, n_s=%d, J=%.3f, h=%.3f)', N, ns, J, h));
grid on;
