function q = packSuperpositionParams(params)
%GCS.PACKSUPERPOSITIONPARAMS Pack nonlinear superposition parameters.
%   The amplitude vector c is intentionally excluded. The order is
%   [theta(:); phi(:); y(:); M_upper(:)].

gcs.private.assertValidSuperpositionParams(params);
[~, N] = size(params.theta);
q = [ ...
    params.theta(:); ...
    params.phi(:); ...
    params.y(:); ...
    gcs.private.packUpperTriangle(params.M, N)];
q = real(q(:));
end
