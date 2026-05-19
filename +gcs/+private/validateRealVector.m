function vec = validateRealVector(vec, name)
validateattributes(vec, {'double'}, {'vector', 'real', 'finite'}, mfilename, char(name));
vec = vec(:);
end
