function basis = sphericalBasis()
%GCS.SPHERICALBASIS Spherical Pauli basis in the fixed order [+1, -1, 0].

data = gcs.private.basisData();
basis = struct();
basis.labels = data.alphaValues;
basis.names = ["plus", "minus", "zero"];
basis.operators = cat(3, data.sigmaPlus, data.sigmaMinus, data.sigmaZero);
basis.indexOf = @(alpha) gcs.private.alphaIndex(alpha);
end
