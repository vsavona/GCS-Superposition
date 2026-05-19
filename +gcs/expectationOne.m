function val = expectationOne(params, n, op, opts)
%GCS.EXPECTATIONONE Single-spin expectation value for X/Y/Z.

if nargin < 4
    opts = struct();
end
opts = gcs.private.mergeOptions(struct("Cache", [], "UseParallel", false), opts);

validateattributes(n, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'n');

if isempty(opts.Cache)
    cache = gcs.private.precomputeCore(params);
    cache = gcs.private.computeRawTables(cache, struct("UseParallel", opts.UseParallel));
else
    cache = opts.Cache;
    if ~isfield(cache, "oneRaw")
        cache = gcs.private.computeRawTables(cache, struct("UseParallel", opts.UseParallel));
    end
end

val = gcs.private.expectationOneCartesianFromCache(cache, n, op);
end
