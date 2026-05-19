function n = numParams(N)
%GCS.NUMPARAMS Number of packed real parameters for N spins.

validateattributes(N, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'N');
n = 4 * N + N * (N - 1) / 2;
end
