function [val, termCache] = evaluateHamiltonianFromCache(H, cache)
val = 0;
termCache = struct();

nOne = numel(H.oneBody.coeff);
nTwo = numel(H.twoBody.coeff);
termCache.one = complex(zeros(nOne, 1));
termCache.two = complex(zeros(nTwo, 1));

for idx = 1:nOne
    termVal = gcs.private.expectationOneCartesianFromCache( ...
        cache, H.oneBody.site(idx), H.oneBody.op(idx));
    termCache.one(idx) = H.oneBody.coeff(idx) * termVal;
end

for idx = 1:nTwo
    termVal = gcs.private.expectationTwoCartesianFromCache( ...
        cache, H.twoBody.site1(idx), H.twoBody.op1(idx), ...
        H.twoBody.site2(idx), H.twoBody.op2(idx));
    termCache.two(idx) = H.twoBody.coeff(idx) * termVal;
end

val = sum(termCache.one) + sum(termCache.two);
end
