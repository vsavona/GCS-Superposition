function vec = validateRealVector(vec, name)
validateattributes(vec, {"double"}, {"vector", "real", "finite"}, mfilename, name);
vec = vec(:);
end
