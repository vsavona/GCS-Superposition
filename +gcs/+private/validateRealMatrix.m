function mat = validateRealMatrix(mat, name, N)
validateattributes(mat, {'double'}, {'2d', 'real', 'finite', 'size', [N, N]}, mfilename, char(name));
end
