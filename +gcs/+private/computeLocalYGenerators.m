function G = computeLocalYGenerators(y)
% G(c,k) gives the coefficient of sigma_k in L_c = i (du/dy_c) u^\dagger.

basis = gcs.private.basisData();
v = y(:);
r = norm(v);

if r < 1e-10
    c0 = 1 - r^2 / 2 + r^4 / 24;
    f = 1 - r^2 / 6 + r^4 / 120;
    g = -1 / 3 + r^2 / 30 - r^4 / 840;
else
    c0 = cos(r);
    f = sin(r) / r;
    g = (r * cos(r) - sin(r)) / r^3;
end

B = zeros(2);
for k = 1:3
    B = B + v(k) * basis.cartesian(:, :, k);
end
u = c0 * basis.I - 1i * f * B;

G = zeros(3, 3);
for c = 1:3
    dB = basis.cartesian(:, :, c);
    du = -(v(c) * f) * basis.I - 1i * (g * v(c) * B + f * dB);
    A = 1i * du * u';
    A = 0.5 * (A + A');
    A = A - 0.5 * trace(A) * basis.I;
    for k = 1:3
        G(c, k) = real(0.5 * trace(A * basis.cartesian(:, :, k)));
    end
end
end
