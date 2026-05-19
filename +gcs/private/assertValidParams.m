function assertValidParams(params)
if ~isstruct(params) || ~all(isfield(params, ["x", "y", "M"]))
    error("gcs:assertValidParams:MissingFields", ...
        "params must be a struct with fields x, y, and M.");
end

x = params.x;
y = params.y;
M = params.M;

validateattributes(x, {"double"}, {"column", "real", "finite"}, mfilename, "params.x");
N = numel(x);
validateattributes(y, {"double"}, {"size", [N, 3], "real", "finite"}, mfilename, "params.y");
validateattributes(M, {"double"}, {"size", [N, N], "real", "finite"}, mfilename, "params.M");

if norm(M - M.', "fro") > 1e-12
    error("gcs:assertValidParams:NonSymmetricM", ...
        "params.M must be symmetric.");
end
if norm(diag(M)) > 1e-12
    error("gcs:assertValidParams:NonZeroDiagonal", ...
        "params.M must have zero diagonal.");
end
end
