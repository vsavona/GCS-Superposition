function val = localSigmaRightFactor(braRow, ketRow, alpha, theta)
phaseUp = exp(1i * theta);
phaseDown = conj(phaseUp);
switch alpha
    case 1
        val = conj(braRow(1)) * phaseDown * ketRow(2);
    case -1
        val = conj(braRow(2)) * phaseUp * ketRow(1);
    otherwise
        error("gcs:localSigmaRightFactor:InvalidAlpha", ...
            "alpha must be +1 or -1.");
end
end
