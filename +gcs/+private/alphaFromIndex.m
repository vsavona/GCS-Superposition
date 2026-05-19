function alpha = alphaFromIndex(idx)
switch idx
    case 1
        alpha = 1;
    case 2
        alpha = -1;
    case 3
        alpha = 0;
    otherwise
        error("gcs:alphaFromIndex:InvalidIndex", ...
            "alpha index must be 1, 2, or 3.");
end
end
