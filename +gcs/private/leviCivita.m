function val = leviCivita(a, b, c)
% Levi-Civita symbol in the cartesian order X=1,Y=2,Z=3.

if nargin == 2
    vals = zeros(1, 3);
    for idx = 1:3
        vals(idx) = gcs.private.leviCivita(a, b, idx);
    end
    val = vals;
    return;
end

perm = [a, b, c];
if numel(unique(perm)) < 3
    val = 0;
    return;
end

if isequal(perm, [1, 2, 3]) || isequal(perm, [2, 3, 1]) || isequal(perm, [3, 1, 2])
    val = 1;
else
    val = -1;
end
end
