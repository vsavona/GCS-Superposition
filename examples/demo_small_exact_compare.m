addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(1);
N = 4;
W_xx = randn(N);
W_yy = randn(N);
W_zz = randn(N);
W_xx = triu(W_xx, 1) + triu(W_xx, 1)';
W_yy = triu(W_yy, 1) + triu(W_yy, 1)';
W_zz = triu(W_zz, 1) + triu(W_zz, 1)';
h_x = randn(N, 1);
h_y = randn(N, 1);
h_z = randn(N, 1);

H = gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z);
params0 = gcs.initParams(N, 'Mode', 'smallRandom', 'Seed', 2);

[E, cache] = gcs.energy(params0, H);
psi = gcs.buildExactState(params0);
Hex = gcs.exactHamiltonian(H);
Eexact = real(psi' * (Hex * psi));

fprintf('GCS energy : %.12f\n', E);
fprintf('Exact check: %.12f\n', Eexact);
fprintf('Abs error  : %.3e\n', abs(E - Eexact));

mx2 = gcs.expectationOne(params0, 2, 'X', struct('Cache', cache));
fprintf('<X_2>      : %.12f%+.12fi\n', real(mx2), imag(mx2));
