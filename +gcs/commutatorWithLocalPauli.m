function Htilde = commutatorWithLocalPauli(H, p, c)
%GCS.COMMUTATORWITHLOCALPAULI Build [H, sigma_c(p)] as a general term list.

validateattributes(p, {'double'}, {'scalar', 'integer', 'positive'}, mfilename, 'p');
cIdx = gcs.private.opIndex(c);
if ~isstruct(H) || ~isfield(H, "N") || p > H.N
    error("gcs:commutatorWithLocalPauli:InvalidInputs", ...
        "H must be a valid Hamiltonian struct and p must satisfy 1 <= p <= H.N.");
end

oneSite = [];
oneOp = uint8([]);
oneCoeff = complex([]);

twoSite1 = [];
twoSite2 = [];
twoOp1 = uint8([]);
twoOp2 = uint8([]);
twoCoeff = complex([]);

for idx = 1:numel(H.oneBody.coeff)
    if H.oneBody.site(idx) ~= p
        continue;
    end
    a = double(H.oneBody.op(idx));
    coeff = H.oneBody.coeff(idx);
    epsVec = gcs.private.leviCivita(a, cIdx);
    for d = 1:3
        if epsVec(d) == 0
            continue;
        end
        oneSite(end + 1, 1) = p; %#ok<AGROW>
        oneOp(end + 1, 1) = uint8(d); %#ok<AGROW>
        oneCoeff(end + 1, 1) = 2i * coeff * epsVec(d); %#ok<AGROW>
    end
end

for idx = 1:numel(H.twoBody.coeff)
    i = H.twoBody.site1(idx);
    j = H.twoBody.site2(idx);
    a = double(H.twoBody.op1(idx));
    b = double(H.twoBody.op2(idx));
    coeff = H.twoBody.coeff(idx);

    if i == p
        epsVec = gcs.private.leviCivita(a, cIdx);
        for d = 1:3
            if epsVec(d) == 0
                continue;
            end
            twoSite1(end + 1, 1) = i; %#ok<AGROW>
            twoSite2(end + 1, 1) = j; %#ok<AGROW>
            twoOp1(end + 1, 1) = uint8(d); %#ok<AGROW>
            twoOp2(end + 1, 1) = uint8(b); %#ok<AGROW>
            twoCoeff(end + 1, 1) = 2i * coeff * epsVec(d); %#ok<AGROW>
        end
    end

    if j == p
        epsVec = gcs.private.leviCivita(b, cIdx);
        for d = 1:3
            if epsVec(d) == 0
                continue;
            end
            twoSite1(end + 1, 1) = i; %#ok<AGROW>
            twoSite2(end + 1, 1) = j; %#ok<AGROW>
            twoOp1(end + 1, 1) = uint8(a); %#ok<AGROW>
            twoOp2(end + 1, 1) = uint8(d); %#ok<AGROW>
            twoCoeff(end + 1, 1) = 2i * coeff * epsVec(d); %#ok<AGROW>
        end
    end
end

fields = complex(zeros(H.N, 3));
for idx = 1:numel(oneCoeff)
    fields(oneSite(idx), oneOp(idx)) = fields(oneSite(idx), oneOp(idx)) + oneCoeff(idx);
end

Htilde = struct();
Htilde.N = H.N;
Htilde.fields = fields;
Htilde.couplings = struct( ...
    "site1", twoSite1, ...
    "site2", twoSite2, ...
    "op1", twoOp1, ...
    "op2", twoOp2, ...
    "coeff", twoCoeff);
Htilde.oneBody = struct("site", oneSite, "op", oneOp, "coeff", oneCoeff);
Htilde.twoBody = Htilde.couplings;
Htilde.original = struct("source", "commutator", "site", p, "op", gcs.private.opChar(cIdx));
end
