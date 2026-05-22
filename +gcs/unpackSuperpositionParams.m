function params = unpackSuperpositionParams(q, template)
%GCS.UNPACKSUPERPOSITIONPARAMS Unpack nonlinear parameters using TEMPLATE.
%   TEMPLATE supplies ns, N, and the unchanged complex amplitudes c.

gcs.private.assertValidSuperpositionParams(template);
[ns, N] = size(template.theta);
q = q(:);
expected = 2 * ns * N + 3 * N + N * (N - 1) / 2;
if numel(q) ~= expected
    error("gcs:unpackSuperpositionParams:WrongLength", ...
        "Expected %d nonlinear parameters, found %d.", expected, numel(q));
end

offset = 0;
theta = reshape(real(q(offset + (1:(ns * N)))), [ns, N]);
offset = offset + ns * N;

phi = reshape(real(q(offset + (1:(ns * N)))), [ns, N]);
offset = offset + ns * N;

y = reshape(real(q(offset + (1:(3 * N)))), [N, 3]);
offset = offset + 3 * N;

upper = real(q(offset + (1:(N * (N - 1) / 2))));
M = gcs.private.unpackUpperTriangle(upper, N);

params = struct("theta", theta, "phi", phi, "c", template.c(:), "y", y, "M", M);
gcs.private.assertValidSuperpositionParams(params);
end
