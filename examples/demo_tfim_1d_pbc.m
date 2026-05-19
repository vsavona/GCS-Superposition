addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(5);
N = 16;
J = 1;
h = 0.99;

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
x0 = -pi/4 * ones(N,1);
y0 = 0.001 .* randn(N,3);
M0 = 0.001 .* triu(randn(N));
M0 = M0 + M0.';
params0 = gcs.initParams(N, "StandardForm", {x0, M0, y0});
% params0 = gcs.initParams(N, 'Mode', 'productrandom', 'Seed', 7);

result = gcs.optimize(H, params0, struct( ...
    'Method', 'natural', ...
    'Metric', 'diag', ...
    'GradMode', 'cached', ...
    'GradBackend', 'optimized', ...
    'UseParallel', false, ...
    'LearningRate', 0.05, ...
    'MaxIter', 800, ...
    'Verbose', true));

fprintf('Initial energy      : %.12f\n', gcs.energy(params0, H));
fprintf('Optimized GCS energy: %.12f\n', result.energy);

if N <= 16
    Hfull = gcs.exactHamiltonian(H);
    exactGround = eigs(Hfull,1,'sr');
    fprintf('Exact ground energy : %.12f\n', exactGround);
    fprintf('Energy error        : %.3e\n', result.energy - exactGround);
end

mx = zeros(N, 1);
zz = zeros(N, 1);
for n = 1:N
    mx(n) = real(gcs.expectationOne(result.params, n, 'X'));
    m = mod(n, N) + 1;
    zz(n) = real(gcs.expectationTwo(result.params, n, 'Z', m, 'Z'));
end

figure('Color', 'w');
% tiledlayout(3, 1);

% nexttile;
plot(result.history.iter, result.history.energy-exactGround, 'LineWidth', 1.5);
xlabel('Iteration');
ylabel('Energy');
yscale log
title(sprintf('1D TFIM with periodic boundary conditions (N=%d, J=%.3f, h=%.3f)', N, J, h));
grid on;

% nexttile;
% plot(1:N, mx, 'o-', 'LineWidth', 1.2, 'MarkerSize', 6);
% xlabel('Site');
% ylabel('<X_n>');
% title('Transverse magnetization');
% grid on;
% 
% nexttile;
% plot(1:N, zz, 's-', 'LineWidth', 1.2, 'MarkerSize', 6);
% xlabel('Bond n-(n+1)');
% ylabel('<Z_n Z_{n+1}>');
% title('Nearest-neighbor ZZ correlations');
% grid on;
