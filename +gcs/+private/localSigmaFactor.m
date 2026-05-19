function val = localSigmaFactor(braRow, ketRow, alpha)
switch alpha
    case 1
        val = conj(braRow(1)) * ketRow(2);
    case -1
        val = conj(braRow(2)) * ketRow(1);
    case 0
        val = conj(braRow(1)) * ketRow(1) - conj(braRow(2)) * ketRow(2);
    otherwise
        error("gcs:localSigmaFactor:InvalidAlpha", ...
            "alpha must be +1, -1, or 0.");
end
end
