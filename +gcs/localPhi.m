function phi = localPhi(x)
%GCS.LOCALPHI Local product-state spinors for the reduced x parametrization.
%   PHI(N,2) has row n = [cos(x_n), sin(x_n)] in the Z basis.

arguments
    x (:,1) double
end

phi = complex([cos(x), sin(x)]);
end
