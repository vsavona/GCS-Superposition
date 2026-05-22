function params = initSuperpositionParams(N, ns, varargin)
%GCS.INITSUPERPOSITIONPARAMS Initialize superposition-GCS parameter structs.
%   PARAMS has fields theta, phi, c, y, M with theta/phi stored as ns-by-N.
%
%   PARAMS = GCS.INITSUPERPOSITIONPARAMS(N, 1, "FromSingleBranch", P)
%   converts a legacy single-branch parameter struct P, using theta=P.x and
%   phi=0. This is the ns=1 compatibility path.

parser = inputParser();
parser.addParameter("Mode", "zeros", @(x) ischar(x) || isstring(x));
parser.addParameter("Seed", [], @(x) isempty(x) || (isscalar(x) && isnumeric(x) && isfinite(x)));
parser.addParameter("ScaleTheta", 1, @(x) isscalar(x) && isnumeric(x) && isreal(x) && isfinite(x));
parser.addParameter("ScalePhi", 1, @(x) isscalar(x) && isnumeric(x) && isreal(x) && isfinite(x));
parser.addParameter("ScaleY", 1, @(x) isscalar(x) && isnumeric(x) && isreal(x) && isfinite(x));
parser.addParameter("ScaleM", 1, @(x) isscalar(x) && isnumeric(x) && isreal(x) && isfinite(x));
parser.addParameter("Theta", [], @(x) isempty(x) || isnumeric(x));
parser.addParameter("Phi", [], @(x) isempty(x) || isnumeric(x));
parser.addParameter("c", [], @(x) isempty(x) || isnumeric(x));
parser.addParameter("y", [], @(x) isempty(x) || isnumeric(x));
parser.addParameter("M", [], @(x) isempty(x) || isnumeric(x));
parser.addParameter("FromSingleBranch", [], @(x) isempty(x) || isstruct(x));
parser.parse(varargin{:});
opts = parser.Results;

validateattributes(N, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'N');
validateattributes(ns, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'ns');

if ~isempty(opts.FromSingleBranch)
    if ns ~= 1
        error("gcs:initSuperpositionParams:SingleBranchOnly", ...
            "FromSingleBranch requires ns=1.");
    end
    old = opts.FromSingleBranch;
    gcs.private.assertValidParams(old);
    if numel(old.x) ~= N
        error("gcs:initSuperpositionParams:SizeMismatch", ...
            "The legacy parameter struct has N=%d, expected N=%d.", numel(old.x), N);
    end
    params = struct( ...
        "theta", old.x(:).', ...
        "phi", zeros(1, N), ...
        "c", complex(1), ...
        "y", old.y, ...
        "M", old.M);
    gcs.private.assertValidSuperpositionParams(params);
    return;
end

if ~isempty(opts.Seed)
    rng(double(opts.Seed), "twister");
end

mode = lower(string(opts.Mode));
switch mode
    case "zeros"
        theta = zeros(ns, N);
        phi = zeros(ns, N);
        y = zeros(N, 3);
        M = zeros(N);
        c = zeros(ns, 1);
        c(1) = 1;
    case "smallrandom"
        theta = opts.ScaleTheta * 1e-2 * randn(ns, N);
        phi = opts.ScalePhi * 1e-2 * randn(ns, N);
        y = opts.ScaleY * 1e-2 * randn(N, 3);
        A = opts.ScaleM * 1e-2 * randn(N);
        M = 0.5 * (A + A.');
        c = complex(randn(ns, 1), randn(ns, 1));
        c = c / norm(c);
    case "productrandom"
        theta = opts.ScaleTheta * (rand(ns, N) - 0.5) * pi / 2;
        phi = opts.ScalePhi * (2 * rand(ns, N) - 1) * pi;
        y = opts.ScaleY * 1e-2 * randn(N, 3);
        A = opts.ScaleM * 1e-2 * randn(N);
        M = 0.5 * (A + A.');
        c = complex(randn(ns, 1), randn(ns, 1));
        c = c / norm(c);
    case "qskinspired"
        theta = opts.ScaleTheta * 0.1 * randn(ns, N);
        phi = opts.ScalePhi * 0.1 * randn(ns, N);
        y = opts.ScaleY * 5e-3 * randn(N, 3);
        A = opts.ScaleM * randn(N) / sqrt(max(N, 1));
        M = 0.5 * (A + A.');
        c = complex(randn(ns, 1), randn(ns, 1));
        c = c / norm(c);
    otherwise
        error("gcs:initSuperpositionParams:UnknownMode", ...
            "Unsupported initialization mode '%s'.", opts.Mode);
end

if ~isempty(opts.Theta)
    theta = opts.Theta;
end
if ~isempty(opts.Phi)
    phi = opts.Phi;
end
if ~isempty(opts.c)
    c = opts.c;
end
if ~isempty(opts.y)
    y = opts.y;
end
if ~isempty(opts.M)
    M = opts.M;
end

params = struct( ...
    "theta", real(theta), ...
    "phi", real(phi), ...
    "c", complex(c(:)), ...
    "y", real(y), ...
    "M", gcs.private.enforceSymmetricZeroDiag(real(M)));
gcs.private.assertValidSuperpositionParams(params);
end
