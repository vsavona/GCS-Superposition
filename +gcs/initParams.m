function params = initParams(N, varargin)
%GCS.INITPARAMS Initialize GCS parameter structs.
%   PARAMS = GCS.INITPARAMS(N) builds a parameter struct with fields x, y, M.
%   In addition to random/zero modes, explicit initial values can be supplied as
%       gcs.initParams(N, 'StandardForm', {x, M, y})
%   using the standard GCS order x, M, y.

parser = inputParser();
parser.addParameter("Mode", "zeros", @(x) ischar(x) || isstring(x));
parser.addParameter("ScaleX", 1, @(x) isscalar(x) && isnumeric(x) && isreal(x) && isfinite(x));
parser.addParameter("ScaleY", 1, @(x) isscalar(x) && isnumeric(x) && isreal(x) && isfinite(x));
parser.addParameter("ScaleM", 1, @(x) isscalar(x) && isnumeric(x) && isreal(x) && isfinite(x));
parser.addParameter("Seed", [], @(x) isempty(x) || (isscalar(x) && isnumeric(x) && isfinite(x)));
parser.addParameter("StandardForm", [], @(x) isempty(x) || (iscell(x) && numel(x) == 3));
parser.parse(varargin{:});
opts = parser.Results;

validateattributes(N, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'N');

if ~isempty(opts.StandardForm)
    [x, M, y] = deal(opts.StandardForm{:});

    validateattributes(x, {'double'}, {'vector', 'real', 'finite', 'numel', N}, mfilename, 'StandardForm{1}');
    validateattributes(M, {'double'}, {'2d', 'real', 'finite', 'size', [N, N]}, mfilename, 'StandardForm{2}');
    validateattributes(y, {'double'}, {'2d', 'real', 'finite', 'size', [N, 3]}, mfilename, 'StandardForm{3}');

    params = struct( ...
        "x", x(:), ...
        "y", y, ...
        "M", gcs.private.enforceSymmetricZeroDiag(M));
    return;
end

if ~isempty(opts.Seed)
    rng(double(opts.Seed), "twister");
end

mode = lower(string(opts.Mode));
switch mode
    case "zeros"
        x = zeros(N, 1);
        y = zeros(N, 3);
        M = zeros(N);
    case "smallrandom"
        x = opts.ScaleX * 1e-2 * randn(N, 1);
        y = opts.ScaleY * 1e-2 * randn(N, 3);
        A = opts.ScaleM * 1e-2 * randn(N);
        M = 0.5 * (A + A.');
    case "productrandom"
        x = opts.ScaleX * (rand(N, 1) - 0.5) * pi / 2;
        y = opts.ScaleY * 1e-2 * randn(N, 3);
        A = opts.ScaleM * 1e-2 * randn(N);
        M = 0.5 * (A + A.');
    case "qskinspired"
        x = opts.ScaleX * 0.1 * randn(N, 1);
        y = opts.ScaleY * 5e-3 * randn(N, 3);
        A = opts.ScaleM * randn(N) / sqrt(max(N, 1));
        M = 0.5 * (A + A.');
    otherwise
        error("gcs:initParams:UnknownMode", ...
            "Unsupported initialization mode '%s'.", opts.Mode);
end

params = struct("x", x, "y", y, "M", gcs.private.enforceSymmetricZeroDiag(M));
end
