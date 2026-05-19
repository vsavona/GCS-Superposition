function idx = alphaIndex(alpha)
switch alpha
    case 1
        idx = 1;
    case -1
        idx = 2;
    case 0
        idx = 3;
    otherwise
        error("gcs:alphaIndex:InvalidAlpha", ...
            "alpha must be one of +1, -1, or 0.");
end
end
