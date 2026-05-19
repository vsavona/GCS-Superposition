addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(5);
Nx = 6;
Ny = 6;
J1 = 1;
J2 = 0.5;
N = Nx * Ny;

% Generate the adjacency matrix
A = square_lattice_first_neighbors(Nx, Ny, 1);
B = square_lattice_second_neighbors(Nx, Ny, 1);

W_xx = J1 .* A + J2 .* B;
W_yy = J1 .* A + J2 .* B;
W_zz = J1 .* A + J2 .* B;

h_x = zeros(N,1);
h_y = zeros(N,1);
h_z = zeros(N,1);

H = gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z);
x0 = -3*pi/4 * ones(N,1);
y0 = 0.001 .* randn(N,3);
M0 = 0.001 .* triu(randn(N));
M0 = M0 + M0.';
params0 = gcs.initParams(N, "StandardForm", {x0, M0, y0});
% params0 = gcs.initParams(N, 'Mode', 'productrandom', 'Seed', 7);

result = gcs.optimize(H, params0, struct( ...
    'Method', 'natural', ...
    'Metric', 'full', ...
    'GradMode', 'cached', ...
    'GradBackend', 'optimized', ...
    'UseParallel', true, ...
    'LearningRate', 0.1, ...
    'MaxIter', 400, ...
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

%%

figure('Color', 'w');
% tiledlayout(3, 1);
% 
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
% 
% 





function A = square_lattice_first_neighbors(N, M, pbc)
    % SQUARE_LATTICE_ADJACENCY_PBC Generates the adjacency matrix for an NxM 
    % square lattice with Periodic Boundary Conditions (forming a torus).
    % Assumes standard MATLAB column-major linear indexing.
    %
    % Inputs:
    %   N - Number of rows 
    %   M - Number of columns 
    %
    % Output:
    %   A - Sparse adjacency matrix of size (N*M) x (N*M)
    
    % 1. Create the 1D ring adjacency matrix for the rows (size N)
    eN = ones(N, 1);
    A_N = spdiags([eN, eN], [-1, 1], N, N);
    
    % Apply periodic boundary condition for the rows
    % (We check >2 to avoid duplicate entries on the diagonal if N=2)
    if (N > 2) && (pbc==1)
        A_N(1, N) = 1;
        A_N(N, 1) = 1;
    end
    
    % 2. Create the 1D ring adjacency matrix for the columns (size M)
    eM = ones(M, 1);
    A_M = spdiags([eM, eM], [-1, 1], M, M);
    
    % Apply periodic boundary condition for the columns
    if (M > 2) && (pbc==1)
        A_M(1, M) = 1;
        A_M(M, 1) = 1;
    end
    
    % 3. Create sparse identity matrices
    I_N = speye(N);
    I_M = speye(M);
    
    % 4. Construct the 2D lattice using the Kronecker sum
    % I_M ⊗ A_N handles vertical nearest-neighbors (now including periodic)
    % A_M ⊗ I_N handles horizontal nearest-neighbors (now including periodic)
    A = kron(I_M, A_N) + kron(A_M, I_N);
end

function A_nn = square_lattice_second_neighbors(N, M, pbc)
    % SQUARE_LATTICE_SECOND_NEIGHBORS Generates the adjacency matrix for 
    % second-nearest (diagonal) neighbors on an NxM lattice.
    % Assumes standard MATLAB column-major linear indexing.
    %
    % Inputs:
    %   N - Number of rows 
    %   M - Number of columns 
    %
    % Output:
    %   A_nn - Sparse adjacency matrix of size (N*M) x (N*M)
    
    % 1. Create the 1D chain adjacency matrix for the rows (size N)
    eN = ones(N, 1);
    A_N = spdiags([eN, eN], [-1, 1], N, N);
    if pbc==1
        A_N(1,N)=1; A_N(N,1)=1;
    end
    
    % 2. Create the 1D chain adjacency matrix for the columns (size M)
    eM = ones(M, 1);
    A_M = spdiags([eM, eM], [-1, 1], M, M);
    if pbc==1
        A_M(1,M)=1; A_M(M,1)=1;
    end
    
    % 3. Construct the 2D second-neighbor lattice using the Kronecker product
    A_nn = kron(A_M, A_N);
end
