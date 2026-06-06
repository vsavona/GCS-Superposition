addpath(fileparts(fileparts(mfilename('fullpath'))));

% Iteratively grow a superposition GCS ansatz by adding one product branch at
% a time. Replace this problem-definition block with any Hamiltonian accepted
% by gcs.makeHamiltonian.

rng(5);
Nx = 6;
Ny = 6;
J1 = 1;
h1 = -3;
N = Nx * Ny;
nsMax = 8;

% Generate the adjacency matrix
A = square_lattice_first_neighbors(Nx, Ny, 1);

W_xx = zeros(N);
W_yy = zeros(N);
W_zz = J1 .* A;

h_x = h1 .* ones(N,1);
h_y = zeros(N,1);
h_z = zeros(N,1);

H = gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z);

% Growth and optimization controls.
smallCoeff = 2e-2;
newThetaScale = 2e-2;
newPhiScale = 2e-2;
nOuterSchedule = 200 .* ones(1,nsMax);
% nOuterSchedule(2) = 200;
nNGSchedule = ones(1,nsMax);
% nNGSchedule(2) = 2;

opt = struct( ...
    "nOuter", nOuterSchedule(1), ...
    "nNG", nNGSchedule(1), ...
    "eta", 0.1, ...
    "metricMode", "full", ...
    "metricRegularization", 1e-4, ...
    "solveMethod", "regularization", ...
    "gramTolerance", 1e-10, ...
    "lineSearch", true, ...
    "lineSearchObjective", "profiledC", ...
    "barrierKappa", 1e-1, ...
    "barrierSchedule", logspace(-1,-5,100), ...
    "hotStop", true, ...
    "hotStopKey", "q", ...
    "verbose", true);

results = cell(nsMax, 1);
initialEnergy = nan(nsMax, 1);
optimizedEnergy = nan(nsMax, 1);
lastNs = 0;

fprintf("\nGrowing superposition GCS from ns=1 to ns=%d\n", nsMax);

params = initialSingleBranchParams(N);
for ns = 1:nsMax
    if ns > 1
        % params = addSmallBranch(results{ns - 1}.params, smallCoeff, ...
        %     newThetaScale, newPhiScale);
        params = cloneLargestBranch(results{ns - 1}.params, ...
            newThetaScale, newPhiScale);
    end

    initialEnergy(ns) = gcs.superpositionEnergy(params, H);
    fprintf("\n=== Optimizing ns=%d ===\n", ns);
    fprintf("Initial energy for ns=%d: %.12f\n", ns, initialEnergy(ns));

    optNs = opt;
    optNs.nOuter = scheduleValue(nOuterSchedule, ns);
    optNs.nNG = scheduleValue(nNGSchedule, ns);
    fprintf("Schedule for ns=%d: nOuter=%d, nNG=%d\n", ns, optNs.nOuter, optNs.nNG);

    results{ns} = gcs.optimizeSuperposition(H, params, optNs);
    optimizedEnergy(ns) = results{ns}.energy;
    lastNs = ns;
    save('tfim.mat',"results")

    fprintf("Optimized energy for ns=%d: %.12f\n", ns, optimizedEnergy(ns));
    if results{ns}.exitFlag == "hotStop"
        fprintf("Hot-stop requested at ns=%d. Continuing growth from the returned parameters.\n", ns);
    end
end

fprintf("\nGrowth summary\n");
fprintf(" ns        initial E          optimized E        improvement\n");
for ns = 1:lastNs
    fprintf("%3d  % .12f  % .12f  % .3e\n", ns, initialEnergy(ns), ...
        optimizedEnergy(ns), optimizedEnergy(ns) - initialEnergy(ns));
end

if N <= 16
    Hfull = gcs.exactHamiltonian(H);
    exactGround = eigs(Hfull, 1, 'smallestreal');
    fprintf("\nExact ground energy: %.12f\n", exactGround);
    fprintf("Final error        : %.3e\n", optimizedEnergy(lastNs) - exactGround);
end

figure("Color", "w");
plot(1:lastNs, optimizedEnergy(1:lastNs), "o-", "LineWidth", 1.5);
xlabel("Number of branches n_s");
ylabel("Optimized energy");
title(sprintf("Growing superposition GCS 2D TFIM PBC (N=%d)", N));
grid on;

function params = initialSingleBranchParams(N)
theta = -pi / 4 * ones(1, N) + 0.01 * randn(1, N);
phi = 0.01 * randn(1, N);
y = 0.001 * randn(N, 3);
M = 0.001 * triu(randn(N), 1);
M = M + M.';

params = gcs.initSuperpositionParams(N, 1, ...
    "Theta", theta, ...
    "Phi", phi, ...
    "c", 1, ...
    "y", y, ...
    "M", M);
end

function value = scheduleValue(schedule, ns)
if isscalar(schedule)
    value = schedule;
else
    value = schedule(min(ns, numel(schedule)));
end
end

function params = addSmallBranch(prevParams, smallCoeff, thetaScale, phiScale)
[nsOld, N] = size(prevParams.theta);
nsNew = nsOld + 1;

theta = zeros(nsNew, N);
phi = zeros(nsNew, N);
theta(1:nsOld, :) = prevParams.theta;
phi(1:nsOld, :) = prevParams.phi;
theta(nsNew, :) = thetaScale * randn(1, N);
phi(nsNew, :) = phiScale * randn(1, N);

oldCoeff = prevParams.c(:);
oldCoeff = oldCoeff / max(norm(oldCoeff), eps);
c = [sqrt(max(0, 1 - smallCoeff ^ 2)) * oldCoeff; smallCoeff];

params = gcs.initSuperpositionParams(N, nsNew, ...
    "Theta", theta, ...
    "Phi", phi, ...
    "c", c, ...
    "y", prevParams.y, ...
    "M", prevParams.M);
end

function params = cloneLargestBranch(prevParams, thetaScale, phiScale)
    % Get dimensions of the current ansatz parameters
    [nsOld, N] = size(prevParams.theta);
    nsNew = nsOld + 1;
    
    % Preallocate new parameter arrays
    theta = zeros(nsNew, N);
    phi = zeros(nsNew, N);
    
    % Carry over previous theta and phi parameters
    theta(1:nsOld, :) = pi + prevParams.theta;
    phi(1:nsOld, :) = prevParams.phi;
    
    % Extract current coefficients
    oldCoeff = prevParams.c(:);
    
    % 1. Find the branch with the largest |c|
    [~, maxIdx] = max(abs(oldCoeff));
    
    % 2. Copy theta, phi, and c into the new branch
    theta(nsNew, :) = prevParams.theta(maxIdx, :);
    phi(nsNew, :) = prevParams.phi(maxIdx, :);
    c = [oldCoeff; oldCoeff(maxIdx)];
    
    % 3. Generate the random small perturbations
    dTheta = thetaScale * randn(1, N);
    dPhi = phiScale * randn(1, N);
    
    % 4. Add the perturbation to the new cloned branch
    theta(nsNew, :) = theta(nsNew, :) + dTheta;
    phi(nsNew, :) = phi(nsNew, :) + dPhi;
    
    % 5. Add the same perturbation (opposite sign) to the original branch
    theta(maxIdx, :) = theta(maxIdx, :) - dTheta;
    phi(maxIdx, :) = phi(maxIdx, :) - dPhi;
    
    % Note: Re-normalizing the coefficient vector to ensure numerical stability 
    % and maintain a valid quantum state norm after duplicating a branch coefficient.
    c = c / max(norm(c), eps);
    
    % Initialize and return the new parameter structure
    params = gcs.initSuperpositionParams(N, nsNew, ...
        "Theta", theta, ...
        "Phi", phi, ...
        "c", c, ...
        "y", prevParams.y, ...
        "M", prevParams.M);
end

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
