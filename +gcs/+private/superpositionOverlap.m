function val = superpositionOverlap(cache, braBranch, ketBranch, varargin)
%SUPERPOSITIONOVERLAP Product overlap with optional local replacements.

braDerivative = [];
ketDerivative = [];
braZSites = [];
ketZSites = [];

if mod(numel(varargin), 2) ~= 0
    error("gcs:superpositionOverlap:InvalidArguments", ...
        "Optional arguments must be name-value pairs.");
end
for idx = 1:2:numel(varargin)
    name = lower(string(varargin{idx}));
    value = varargin{idx + 1};
    switch name
        case "braderivative"
            braDerivative = value;
        case "ketderivative"
            ketDerivative = value;
        case "brazsites"
            braZSites = value;
        case "ketzsites"
            ketZSites = value;
        otherwise
            error("gcs:superpositionOverlap:UnknownOption", ...
                "Unknown option '%s'.", varargin{idx});
    end
end

if isempty(braDerivative) && isempty(ketDerivative) ...
        && isempty(braZSites) && isempty(ketZSites)
    val = cache.S(braBranch, ketBranch);
    return;
end

local = reshape(cache.localS(braBranch, ketBranch, :), [], 1);
affected = [braZSites(:); ketZSites(:)];
if ~isempty(braDerivative)
    affected(end + 1, 1) = braDerivative.site;
end
if ~isempty(ketDerivative)
    affected(end + 1, 1) = ketDerivative.site;
end
affected = unique(affected);

overrideValues = complex(zeros(numel(affected), 1));
for idx = 1:numel(affected)
    site = affected(idx);
    braUp = cache.localSpinor(braBranch, site, 1);
    braDown = cache.localSpinor(braBranch, site, 2);
    ketUp = cache.localSpinor(ketBranch, site, 1);
    ketDown = cache.localSpinor(ketBranch, site, 2);

    if ~isempty(braDerivative) && braDerivative.site == site
        switch lower(string(braDerivative.kind))
            case "theta"
                braUp = cache.dThetaSpinor(braBranch, site, 1);
                braDown = cache.dThetaSpinor(braBranch, site, 2);
            case "phi"
                braUp = cache.dPhiSpinor(braBranch, site, 1);
                braDown = cache.dPhiSpinor(braBranch, site, 2);
            otherwise
                error("gcs:superpositionOverlap:UnknownDerivative", ...
                    "Derivative kind must be theta or phi.");
        end
    end

    if ~isempty(ketDerivative) && ketDerivative.site == site
        switch lower(string(ketDerivative.kind))
            case "theta"
                ketUp = cache.dThetaSpinor(ketBranch, site, 1);
                ketDown = cache.dThetaSpinor(ketBranch, site, 2);
            case "phi"
                ketUp = cache.dPhiSpinor(ketBranch, site, 1);
                ketDown = cache.dPhiSpinor(ketBranch, site, 2);
            otherwise
                error("gcs:superpositionOverlap:UnknownDerivative", ...
                    "Derivative kind must be theta or phi.");
        end
    end

    nZ = nnz(braZSites(:) == site) + nnz(ketZSites(:) == site);
    if mod(nZ, 2) == 1
        ketDown = -ketDown;
    end
    overrideValues(idx) = conj(braUp) * ketUp + conj(braDown) * ketDown;
end
val = gcs.private.productWithOverrides(local, affected, overrideValues);
end
