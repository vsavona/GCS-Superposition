addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(5);
Nx = 4;
Ny = 4;
J1 = 1;
J2 = 0.5;
N = Nx * Ny;
ns = 7;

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

% theta0 = -pi / 4 * ones(ns, N) + 0.01 * randn(ns, N);
% phi0 = 0.01 * randn(ns, N);
[theta0, phi0] = spiralStatesJ1J2(Nx);
theta0 = theta0 + 0.01 * randn(ns, N);
y0 = 0.001 * randn(N, 3);
M0 = 0.001 * triu(randn(N), 1);
M0 = M0 + M0.';
c0 = ones(ns, 1) / sqrt(ns);

params0 = result.params;
% params0 = gcs.initSuperpositionParams(N, ns, ...
%     "Theta", theta0, ...
%     "Phi", phi0, ...
%     "c", c0, ...
%     "y", y0, ...
%     "M", M0);
%     "Mode", "smallRandom");

% Start from the optimal amplitudes for the initial nonlinear parameters.
% [Hbranch0, S0] = gcs.superpositionMatrices(params0, H);
% params0.c = gcs.solveSuperpositionAmplitudes(Hbranch0, S0);

ks = [0.05.*ones(1,10),0.005.*ones(1,10),0.0005.*ones(1,10),0.00005.*ones(1,10)];
result = gcs.optimizeSuperposition(H, params0, struct( ...
    "nOuter", 300, ...
    "nNG", 1, ...
    "eta", 0.1, ...
    "metricMode", "full", ...
    "metricRegularization", 1e-5, ...
    "solveMethod", "pinv", ...
    "gramTolerance", 1e-10, ...
    "lineSearch", true, ...
    "barrierKappa", 1.0, ...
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

%%
figure('Color', 'w');
if haveExactGround
    semilogy(result.history.outer, result.history.energy - exactGround, 'LineWidth', 1.5);
    ylabel('Energy error');
else
    plot(result.history.outer, result.history.energy, 'LineWidth', 1.5);
    ylabel('Energy');
end
xlabel('Outer iteration');
title(sprintf('Superposition GCS 2D j1j2 PBC (N=%d, n_s=%d, J1=%.3f, J2=%.3f)', N, ns, J1, J2));
grid on;


%%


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
