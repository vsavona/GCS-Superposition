function val = localZDiagFactor(braRow, ketRow, theta)
phaseUp = exp(1i * theta);
phaseDown = conj(phaseUp);
val = conj(braRow(1)) * phaseUp * ketRow(1) - conj(braRow(2)) * phaseDown * ketRow(2);
end
