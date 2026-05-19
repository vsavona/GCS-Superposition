function params = unpackParams(theta, N)
%GCS.UNPACKPARAMS Unpack parameters from [x(:); y(:); M_upper(:)].

validateattributes(N, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'N');
theta = theta(:);

expected = gcs.numParams(N);
if numel(theta) ~= expected
    error("gcs:unpackParams:WrongLength", ...
        "Expected theta to have %d elements for N=%d, but found %d.", ...
        expected, N, numel(theta));
end

offset = 0;
x = real(theta(offset + (1:N)));
offset = offset + N;

y = reshape(real(theta(offset + (1:(3 * N)))), [N, 3]);
offset = offset + 3 * N;

upper = real(theta(offset + (1:(N * (N - 1) / 2))));
M = gcs.private.unpackUpperTriangle(upper, N);

params = struct("x", x, "y", y, "M", M);
end
