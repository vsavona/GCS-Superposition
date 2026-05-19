function theta = packParams(params)
%GCS.PACKPARAMS Pack parameters as [x(:); y(:); M_upper(:)].

gcs.private.assertValidParams(params);
N = numel(params.x);
theta = [params.x(:); params.y(:); gcs.private.packUpperTriangle(params.M, N)];
theta = real(theta(:));
end
