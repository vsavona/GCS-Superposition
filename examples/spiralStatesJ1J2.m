function [thetaMat, phiMat] = spiralStatesJ1J2(N)
%SPIRALSTATESJ1J2_NODUPLICATE
%
%   Returns the spiral product states for the J1-J2 square lattice at
%   J2/J1 = 1/2, excluding the duplicated (pi,pi) state.
%
%   [thetaMat, phiMat] = spiralStatesJ1J2_noDuplicate(N)
%
%   The output matrices have size (2N-1) x (N^2) for even N.
%
%   For N = 4, this returns 7 states.
%
%   Local spin convention:
%
%       |n> = cos(theta)|up> + exp(i phi) sin(theta)|down>.
%
%   Equatorial spins correspond to theta = pi/4.
%
%   The two spiral families are:
%
%       Q = (pi, q_m)
%       Q = (q_m, pi)
%
%   with q_m = 2*pi*m/N.
%
%   The duplicate occurs for q_m = pi, i.e. m = N/2.

    if mod(N,2) ~= 0
        error('This no-duplicate construction assumes even N, so that q_m = pi is included.');
    end

    nSites = N^2;
    nStates = 2*N - 1;

    thetaMat = zeros(nStates, nSites);
    phiMat   = zeros(nStates, nSites);

    % All spins lie in the xy plane.
    thetaMat(:,:) = pi/4;

    % Lattice coordinates r = (x,y), with x,y = 0,...,N-1.
    % Site ordering: site = 1 + x + N*y, so x runs fastest.
    [X, Y] = meshgrid(0:N-1, 0:N-1);
    x = reshape(X.', 1, []);
    y = reshape(Y.', 1, []);

    row = 0;

    % First family: Q = (pi, q_m), m = 0,...,N-1
    for m = 0:N-1
        q = 2*pi*m/N;

        row = row + 1;
        phiMat(row, :) = mod(pi*x + q*y, 2*pi);
    end

    % Second family: Q = (q_m, pi), excluding q_m = pi
    for m = 0:N-1
        if m == N/2
            continue;   % skip duplicate Q = (pi, pi)
        end

        q = 2*pi*m/N;

        row = row + 1;
        phiMat(row, :) = mod(q*x + pi*y, 2*pi);
    end
end