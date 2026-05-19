function idx = opIndex(op)
if isnumeric(op)
    validateattributes(op, {"numeric"}, {"scalar", "integer", ">=", 1, "<=", 3}, mfilename, "op");
    idx = double(op);
    return;
end

op = upper(string(op));
switch op
    case "X"
        idx = 1;
    case "Y"
        idx = 2;
    case "Z"
        idx = 3;
    otherwise
        error("gcs:opIndex:InvalidOperator", ...
            "Operator must be one of X, Y, or Z.");
end
end
