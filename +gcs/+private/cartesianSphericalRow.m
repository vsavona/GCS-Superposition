function row = cartesianSphericalRow(op)
opIdx = gcs.private.opIndex(op);
switch opIdx
    case 1
        row = [1, 1, 0];
    case 2
        row = [-1i, 1i, 0];
    case 3
        row = [0, 0, 1];
    otherwise
        error("gcs:cartesianSphericalRow:InvalidOperator", ...
            "Operator must be one of X, Y, or Z.");
end
end
