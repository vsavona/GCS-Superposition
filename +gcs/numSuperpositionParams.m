function n = numSuperpositionParams(N, ns)
%GCS.NUMSUPERPOSITIONPARAMS Number of nonlinear superposition parameters.
validateattributes(N, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'N');
validateattributes(ns, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'ns');
n = 2 * ns * N + 3 * N + N * (N - 1) / 2;
end
