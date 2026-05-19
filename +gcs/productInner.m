function val = productInner(phiA, phiB, varargin)
%GCS.PRODUCTINNER Inner product of two product states stored as N-by-2 arrays.

parser = inputParser();
parser.addParameter("Stable", false, @(x) isscalar(x) && (islogical(x) || isnumeric(x)));
parser.parse(varargin{:});
useStable = logical(parser.Results.Stable);

validateattributes(phiA, {'double'}, {'2d'}, mfilename, 'phiA');
validateattributes(phiB, {'double'}, {'2d'}, mfilename, 'phiB');
if size(phiA, 2) ~= 2 || ~isequal(size(phiA), size(phiB))
    error("gcs:productInner:SizeMismatch", ...
        "phiA and phiB must both be N-by-2 arrays of the same size.");
end

local = sum(conj(phiA) .* phiB, 2);
if ~useStable
    val = prod(local);
    return;
end

if any(local == 0)
    val = 0;
    return;
end

val = exp(sum(log(abs(local))) + 1i * sum(angle(local)));
end
