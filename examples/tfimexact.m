
n = 16;
J = 1.0;
h = 0.7;

Id = speye(2);
X = sparse([0 1; 1 0]);
Y = sparse([0 -1i; 1i 0]);
Z = sparse([1 0; 0 -1]);

Xn = cell(1,n);
ZZn = cell(1,n);

Xn{1} = kron(X,speye(2^(n-1)));
for j=2:n-1
    Xn{j} = kron(kron(speye(2^(j-1)),X),speye(2^(n-j)));
end
Xn{n} = kron(speye(2^(n-1)),X);

ZZn{1} = kron(Z,kron(Z,speye(2^(n-2))));
for j=2:n-2
    ZZn{j} = kron(kron(speye(2^(j-1)),kron(Z,Z)),speye(2^(n-j-1)));
end
ZZn{n-1} = kron(speye(2^(n-2)),kron(Z,Z));
ZZn{n} = kron(kron(Z,speye(2^(n-2))),Z);

H = sparse(2^n,2^n);

for j=1:n
    H = H + h .* Xn{j};
end

for j=1:n
    H = H + J .* ZZn{j};
end

ene = eigs(H,1,'sr');
display(ene)

