function M = unpackUpperTriangle(upper, N)
M = zeros(N, N);
mask = triu(true(N), 1);
M(mask) = upper(:);
M = M + M.';
end
