function assertValidSuperpositionParams(params)
if ~isstruct(params) || ~all(isfield(params, ["theta", "phi", "c", "y", "M"]))
    error("gcs:assertValidSuperpositionParams:MissingFields", ...
        "params must contain fields theta, phi, c, y, and M.");
end

theta = params.theta;
phi = params.phi;
c = params.c;
y = params.y;
M = params.M;

validateattributes(theta, {'double'}, {'2d', 'real', 'finite'}, mfilename, 'params.theta');
[ns, N] = size(theta);
validateattributes(phi, {'double'}, {'size', [ns, N], 'real', 'finite'}, mfilename, 'params.phi');
validateattributes(c, {'double'}, {'column', 'finite', 'numel', ns}, mfilename, 'params.c');
validateattributes(y, {'double'}, {'size', [N, 3], 'real', 'finite'}, mfilename, 'params.y');
validateattributes(M, {'double'}, {'size', [N, N], 'real', 'finite'}, mfilename, 'params.M');

if norm(M - M.', "fro") > 1e-12 * max(1, norm(M, "fro"))
    error("gcs:assertValidSuperpositionParams:NonSymmetricM", ...
        "params.M must be symmetric.");
end
if any(abs(diag(M)) > 1e-12)
    error("gcs:assertValidSuperpositionParams:NonZeroDiagonal", ...
        "params.M must have zero diagonal.");
end
end
