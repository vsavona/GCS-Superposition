function val = productMatrixElement(phiBra, localOps, phiKet)
%GCS.PRODUCTMATRIXELEMENT Factorized product-state matrix element.
%   LOCALOPS is a struct array with fields:
%       - site: 1-based site index
%       - matrix: 2-by-2 local operator

validateattributes(phiBra, {'double'}, {'2d'}, mfilename, 'phiBra');
validateattributes(phiKet, {'double'}, {'2d'}, mfilename, 'phiKet');
if size(phiBra, 2) ~= 2 || ~isequal(size(phiBra), size(phiKet))
    error("gcs:productMatrixElement:SizeMismatch", ...
        "phiBra and phiKet must both be N-by-2 arrays of the same size.");
end

N = size(phiBra, 1);
local = sum(conj(phiBra) .* phiKet, 2);

if ~isempty(localOps)
    if ~isstruct(localOps) || ~all(isfield(localOps, ["site", "matrix"]))
        error("gcs:productMatrixElement:InvalidLocalOps", ...
            "localOps must be a struct array with fields 'site' and 'matrix'.");
    end
    for idx = 1:numel(localOps)
        site = localOps(idx).site;
        op = localOps(idx).matrix;
        if site < 1 || site > N || site ~= floor(site)
            error("gcs:productMatrixElement:InvalidSite", ...
                "Invalid site index %g in localOps.", site);
        end
        if ~isequal(size(op), [2, 2])
            error("gcs:productMatrixElement:InvalidMatrix", ...
                "localOps(%d).matrix must be 2-by-2.", idx);
        end
        local(site) = conj(phiBra(site, :)) * op * phiKet(site, :).';
    end
end

val = prod(local);
end
