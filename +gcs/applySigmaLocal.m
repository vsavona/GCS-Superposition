function phiOut = applySigmaLocal(phi, n, alpha)
%GCS.APPLYSIGMALOCAL Apply sigma_alpha to row n of an N-by-2 product-state array.

arguments
    phi (:,2) double
    n (1,1) double {mustBeInteger, mustBePositive}
    alpha (1,1) double {mustBeMember(alpha, [-1 0 1])}
end

N = size(phi, 1);
if n > N
    error("gcs:applySigmaLocal:IndexOutOfRange", ...
        "Site index n=%d exceeds N=%d.", n, N);
end

phiOut = phi;
row = phiOut(n, :);
switch alpha
    case 1
        phiOut(n, :) = [row(2), 0];
    case -1
        phiOut(n, :) = [0, row(1)];
    case 0
        phiOut(n, :) = [row(1), -row(2)];
end
end
