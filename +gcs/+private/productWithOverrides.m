function val = productWithOverrides(baseLocalFactors, overrideIndices, overrideValues, tol)
%PRODUCTWITHOVERRIDES Product with robust one-site/two-site replacements.
if nargin < 4 || isempty(tol)
    tol = 1e-12;
end

baseLocalFactors = baseLocalFactors(:);
overrideIndices = overrideIndices(:);
overrideValues = overrideValues(:);

if isempty(overrideIndices)
    val = prod(baseLocalFactors);
    return;
end

[overrideIndices, order] = sort(overrideIndices);
overrideValues = overrideValues(order);

if any(abs(baseLocalFactors(overrideIndices)) < tol)
    local = baseLocalFactors;
    local(overrideIndices) = overrideValues;
    val = prod(local);
    return;
end

val = prod(baseLocalFactors) * prod(overrideValues ./ baseLocalFactors(overrideIndices));
end
