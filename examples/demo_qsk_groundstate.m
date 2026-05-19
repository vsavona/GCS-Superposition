addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(3);
N = 20;
g = 0.8;
hLongitudinal = 0.1;

J = triu(randn(N) / sqrt(N), 1);
J = J + J';

W_xx = zeros(N);
W_yy = zeros(N);
W_zz = -J;
h_x = -g * ones(N, 1);
h_y = zeros(N, 1);
h_z = -hLongitudinal * ones(N, 1);

H = gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z);
params0 = gcs.initParams(N, 'Mode', 'qskInspired', 'Seed', 4);

result = gcs.optimize(H, params0, struct( ...
    'Method', 'natural', ...
    'Metric', 'diag', ...
    'GradMode', 'cached', ...
    'LearningRate', 0.15, ...
    'MaxIter', 100, ...
    'Verbose', true));

figure('Color', 'w');
plot(result.history.iter, result.history.energy, 'LineWidth', 1.5);
xlabel('Iteration');
ylabel('Energy');
title('GCS natural-gradient optimization for a QSK-style Hamiltonian');
grid on;
