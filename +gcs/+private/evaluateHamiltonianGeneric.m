function val = evaluateHamiltonianGeneric(H, core, phiBra, phiKet)
val = 0;

for idx = 1:numel(H.oneBody.coeff)
    val = val + H.oneBody.coeff(idx) * gcs.private.expectationOneCartesianGeneric( ...
        core, phiBra, phiKet, H.oneBody.site(idx), H.oneBody.op(idx));
end

for idx = 1:numel(H.twoBody.coeff)
    val = val + H.twoBody.coeff(idx) * gcs.private.expectationTwoCartesianGeneric( ...
        core, phiBra, phiKet, H.twoBody.site1(idx), H.twoBody.op1(idx), ...
        H.twoBody.site2(idx), H.twoBody.op2(idx));
end
end
