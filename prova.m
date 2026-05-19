
% Define lattice dimensions
N = 4; % Rows
M = 5; % Columns

% Generate the adjacency matrix
A = square_lattice_first_neighbors(N, M, 1);
B = square_lattice_second_neighbors(N, M, 1);

% Visualizing the sparsity pattern of the matrix
figure;
subplot(1,2,1);
spy(A);
title(sprintf('Sparsity Pattern (%d x %d lattice)', N, M));

% Plotting the actual lattice graph (Requires R2015b or later)
subplot(1,2,2);
G = graph(A);
% Extract grid coordinates for plotting
[X, Y] = meshgrid(1:M, 1:N);
p = plot(G, 'XData', X(:), 'YData', Y(:));
p.NodeColor = 'r';
p.MarkerSize = 6;
title('Lattice Connectivity');
axis equal;
axis off;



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
