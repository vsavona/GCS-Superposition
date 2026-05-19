function op = opChar(idx)
validateattributes(idx, {"numeric"}, {"scalar", "integer", ">=", 1, "<=", 3}, mfilename, "idx");
ops = ["X", "Y", "Z"];
op = ops(idx);
end
