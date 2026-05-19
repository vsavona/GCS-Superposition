function basis = basisData()
% Private cached single-spin operator data.

persistent data
if isempty(data)
    X = [0, 1; 1, 0];
    Y = [0, -1i; 1i, 0];
    Z = [1, 0; 0, -1];
    I = eye(2);
    sigmaPlus = (X + 1i * Y) / 2;
    sigmaMinus = (X - 1i * Y) / 2;

    data = struct();
    data.I = I;
    data.X = X;
    data.Y = Y;
    data.Z = Z;
    data.cartesian = cat(3, X, Y, Z);
    data.sigmaPlus = sigmaPlus;
    data.sigmaMinus = sigmaMinus;
    data.sigmaZero = Z;
    data.spherical = cat(3, sigmaPlus, sigmaMinus, Z);
    data.alphaValues = [1, -1, 0];
    data.alphaNames = ["plus", "minus", "zero"];
    data.cartesianNames = ["X", "Y", "Z"];
end

basis = data;
end
