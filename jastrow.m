addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(5);
Nx = 4;
Ny = 4;
J1 = 1;
h1 = -3;
N = Nx * Ny;
ns = 1;

% Generate the adjacency matrix
A = square_lattice_first_neighbors(Nx, Ny, 1);

W_xx = zeros(N);
W_yy = zeros(N);
W_zz = J1 .* A;

h_x = h1 .* ones(N,1);
h_y = zeros(N,1);
h_z = zeros(N,1);

H = gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z);

K0 = 0.05;

opts = struct();
opts.MaxIter = 200;
opts.NumSamples = 100000;
opts.BurnInSweeps = 20000;
opts.SweepsBetweenSamples = 4;
opts.StepSize = 0.01;
opts.DiagShift = 0.001;
opts.MaxUpdateNorm = 0.2;
opts.InitialScale = 0;
opts.InitialA = zeros(N,1);
opts.InitialJ = -K0 * full(A);
opts.ComplexParameters = false;
opts.Verbose = true;
opts.Seed = 1;

res = spinJastrowVMC(H, opts);

fprintf("Final variational energy: %.12f\n", res.energy);

figure;
% plot(res.history.energy, "LineWidth", 1.5);
plot(abs(res.history.energy-exactGround)./abs(exactGround), "LineWidth", 1.5);
xlabel("Iteration");
ylabel("Energy");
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
