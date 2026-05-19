function P = pauli(op)
%GCS.PAULI Return Pauli and spherical-basis single-spin operators.
%   P = GCS.PAULI(OP) accepts OP in {'I','X','Y','Z','+','-','0'}.
%   P = GCS.PAULI() returns a struct collecting the full basis.

basis = gcs.private.basisData();
if nargin == 0
    P = basis;
    return;
end

op = upper(string(op));
switch op
    case "I"
        P = basis.I;
    case "X"
        P = basis.X;
    case "Y"
        P = basis.Y;
    case "Z"
        P = basis.Z;
    case "+"
        P = basis.sigmaPlus;
    case "-"
        P = basis.sigmaMinus;
    case "0"
        P = basis.sigmaZero;
    otherwise
        error("gcs:pauli:UnknownOperator", ...
            "Unsupported operator '%s'.", op);
end
end
