function H = makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z, varargin)
%GCS.MAKEHAMILTONIAN Build a validated Hamiltonian struct.

parser = inputParser();
parser.addParameter("SymmetrizeW", false, @(x) isscalar(x) && (islogical(x) || isnumeric(x)));
parser.addParameter("DropTolerance", 0, @(x) isscalar(x) && isnumeric(x) && isreal(x) && x >= 0);
parser.parse(varargin{:});
opts = parser.Results;

h_x = gcs.private.validateRealVector(h_x, "h_x");
h_y = gcs.private.validateRealVector(h_y, "h_y");
h_z = gcs.private.validateRealVector(h_z, "h_z");
N = numel(h_x);

if numel(h_y) ~= N || numel(h_z) ~= N
    error("gcs:makeHamiltonian:FieldSizeMismatch", ...
        "h_x, h_y, and h_z must have the same length.");
end

W_xx = gcs.private.validateRealMatrix(W_xx, "W_xx", N);
W_yy = gcs.private.validateRealMatrix(W_yy, "W_yy", N);
W_zz = gcs.private.validateRealMatrix(W_zz, "W_zz", N);

if opts.SymmetrizeW
    W_xx = 0.5 * (W_xx + W_xx.');
    W_yy = 0.5 * (W_yy + W_yy.');
    W_zz = 0.5 * (W_zz + W_zz.');
end

dropTol = opts.DropTolerance;
fields = [h_x, h_y, h_z];
fields(abs(fields) <= dropTol) = 0;

oneBody = struct( ...
    "site", [], ...
    "op", zeros(0, 1, "uint8"), ...
    "coeff", zeros(0, 1));

% Match the column-major ordering of fields(:):
%   [hx(:); hy(:); hz(:)]
[siteGrid, opGrid] = ndgrid((1:N).', uint8(1:3));
sites = siteGrid(:);
ops = opGrid(:);
coeff = reshape(fields, [], 1);
keep = abs(coeff) > dropTol;
oneBody.site = sites(keep);
oneBody.op = ops(keep);
oneBody.coeff = complex(coeff(keep));

mask = triu(true(N), 1);
ij = find(mask);
[rows, cols] = ind2sub([N, N], ij);

coeffXX = W_xx(mask);
coeffYY = W_yy(mask);
coeffZZ = W_zz(mask);

twoSite1 = [];
twoSite2 = [];
twoOp1 = uint8([]);
twoOp2 = uint8([]);
twoCoeff = complex([]);

for opIdx = 1:3
    switch opIdx
        case 1
            coeffThis = coeffXX;
        case 2
            coeffThis = coeffYY;
        otherwise
            coeffThis = coeffZZ;
    end
    keepThis = abs(coeffThis) > dropTol;
    twoSite1 = [twoSite1; rows(keepThis)]; %#ok<AGROW>
    twoSite2 = [twoSite2; cols(keepThis)]; %#ok<AGROW>
    twoOp1 = [twoOp1; repmat(uint8(opIdx), nnz(keepThis), 1)]; %#ok<AGROW>
    twoOp2 = [twoOp2; repmat(uint8(opIdx), nnz(keepThis), 1)]; %#ok<AGROW>
    twoCoeff = [twoCoeff; complex(coeffThis(keepThis))]; %#ok<AGROW>
end

couplings = struct( ...
    "site1", twoSite1, ...
    "site2", twoSite2, ...
    "op1", twoOp1, ...
    "op2", twoOp2, ...
    "coeff", twoCoeff);

H = struct();
H.N = N;
H.fields = fields;
H.couplings = couplings;
H.oneBody = oneBody;
H.twoBody = couplings;
H.original = struct( ...
    "W_xx", W_xx, ...
    "W_yy", W_yy, ...
    "W_zz", W_zz, ...
    "h_x", h_x, ...
    "h_y", h_y, ...
    "h_z", h_z, ...
    "symmetrized", logical(opts.SymmetrizeW), ...
    "dropTolerance", dropTol);
end
