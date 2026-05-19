function M = enforceSymmetricZeroDiag(M)
M = real(0.5 * (M + M.'));
M(1:size(M, 1)+1:end) = 0;
end
