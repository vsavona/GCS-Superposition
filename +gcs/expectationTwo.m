function val = expectationTwo(params, n, op1, m, op2, opts)
%GCS.EXPECTATIONTWO Two-spin expectation value for X/Y/Z pairs.

if nargin < 6
    opts = struct();
end
opts = gcs.private.mergeOptions(struct("Cache", [], "UseParallel", false), opts);

validateattributes(n, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'n');
validateattributes(m, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'm');

if isempty(opts.Cache)
    cache = gcs.private.precomputeCore(params);
    cache = gcs.private.computeRawTables(cache, struct("UseParallel", opts.UseParallel));
else
    cache = opts.Cache;
    if ~isfield(cache, "twoRaw")
        cache = gcs.private.computeRawTables(cache, struct("UseParallel", opts.UseParallel));
    end
end

val = gcs.private.expectationTwoCartesianFromCache(cache, n, op1, m, op2);
end
