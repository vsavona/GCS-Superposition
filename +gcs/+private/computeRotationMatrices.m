function R = computeRotationMatrices(y)
% R(n,a,alpha) in cartesian a in {X,Y,Z} and spherical alpha in [+,-,0].

basis = gcs.private.basisData();
N = size(y, 1);
R = complex(zeros(N, 3, 3));

for n = 1:N
    u = expm(-1i * (y(n, 1) * basis.X + y(n, 2) * basis.Y + y(n, 3) * basis.Z));
    for a = 1:3
        A = u' * basis.cartesian(:, :, a) * u;
        coeff = [A(1, 2), A(2, 1), 0.5 * (A(1, 1) - A(2, 2))];
        R(n, a, :) = coeff;
    end
end
end
