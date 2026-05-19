function upper = packUpperTriangle(M, N)
mask = triu(true(N), 1);
upper = M(mask);
end
