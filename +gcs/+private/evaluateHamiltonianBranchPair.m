function val = evaluateHamiltonianBranchPair(H, cache, braBranch, ketBranch, varargin)
parser = inputParser();
parser.addParameter("BraState", [], @(x) isempty(x) || isnumeric(x));
parser.addParameter("KetState", [], @(x) isempty(x) || isnumeric(x));
parser.addParameter("BraDerivative", [], @(x) isempty(x) || isstruct(x));
parser.addParameter("KetDerivative", [], @(x) isempty(x) || isstruct(x));
parser.addParameter("BraZSites", [], @(x) isempty(x) || isnumeric(x));
parser.addParameter("KetZSites", [], @(x) isempty(x) || isnumeric(x));
parser.parse(varargin{:});
opts = parser.Results;

if isempty(opts.BraState)
    phiBra = gcs.private.superpositionBranchState(cache, braBranch);
else
    phiBra = opts.BraState;
end
if isempty(opts.KetState)
    phiKet = gcs.private.superpositionBranchState(cache, ketBranch);
else
    phiKet = opts.KetState;
end

if ~isempty(opts.BraDerivative)
    site = opts.BraDerivative.site;
    switch lower(string(opts.BraDerivative.kind))
        case "theta"
            phiBra(site, :) = squeeze(cache.dThetaSpinor(braBranch, site, :)).';
        case "phi"
            phiBra(site, :) = squeeze(cache.dPhiSpinor(braBranch, site, :)).';
        otherwise
            error("gcs:evaluateHamiltonianBranchPair:UnknownDerivative", ...
                "Derivative kind must be theta or phi.");
    end
end
if ~isempty(opts.KetDerivative)
    site = opts.KetDerivative.site;
    switch lower(string(opts.KetDerivative.kind))
        case "theta"
            phiKet(site, :) = squeeze(cache.dThetaSpinor(ketBranch, site, :)).';
        case "phi"
            phiKet(site, :) = squeeze(cache.dPhiSpinor(ketBranch, site, :)).';
        otherwise
            error("gcs:evaluateHamiltonianBranchPair:UnknownDerivative", ...
                "Derivative kind must be theta or phi.");
    end
end

if ~isempty(opts.BraZSites)
    phiBra = gcs.private.applyLocalZRows(phiBra, opts.BraZSites);
end
if ~isempty(opts.KetZSites)
    phiKet = gcs.private.applyLocalZRows(phiKet, opts.KetZSites);
end

val = gcs.private.evaluateHamiltonianGeneric(H, cache.core, phiBra, phiKet);
end
