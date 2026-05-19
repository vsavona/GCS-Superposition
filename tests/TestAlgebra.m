classdef TestAlgebra < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addRootPath(~)
            addpath(fileparts(fileparts(mfilename('fullpath'))));
        end
    end

    methods (Test)
        function testPauliAndSphericalBasis(testCase)
            basis = gcs.pauli();
            testCase.verifyEqual(gcs.pauli('+'), (basis.X + 1i * basis.Y) / 2, 'AbsTol', 1e-14);
            testCase.verifyEqual(gcs.pauli('-'), (basis.X - 1i * basis.Y) / 2, 'AbsTol', 1e-14);
            testCase.verifyEqual(gcs.pauli('0'), basis.Z, 'AbsTol', 1e-14);

            sph = gcs.sphericalBasis();
            testCase.verifyEqual(sph.labels, [1, -1, 0]);
            testCase.verifyEqual(sph.operators(:, :, 3), basis.Z, 'AbsTol', 1e-14);
        end

        function testPauliCommutatorSigns(testCase)
            X = gcs.pauli('X');
            Y = gcs.pauli('Y');
            Z = gcs.pauli('Z');
            testCase.verifyEqual(X * Y - Y * X, 2i * Z, 'AbsTol', 1e-14);
            testCase.verifyEqual(Y * Z - Z * Y, 2i * X, 'AbsTol', 1e-14);
            testCase.verifyEqual(Z * X - X * Z, 2i * Y, 'AbsTol', 1e-14);
        end

        function testCommutatorHamiltonianHelper(testCase)
            N = 2;
            Wxx = [0 0.7; 0.7 0];
            Wyy = zeros(N);
            Wzz = zeros(N);
            hx = [0.1; -0.2];
            hy = zeros(N, 1);
            hz = zeros(N, 1);
            H = gcs.makeHamiltonian(Wxx, Wyy, Wzz, hx, hy, hz);
            Htilde = gcs.commutatorWithLocalPauli(H, 1, 'Y');

            Hex = full(gcs.exactHamiltonian(H));
            HtildeEx = full(gcs.exactHamiltonian(Htilde));
            X = gcs.pauli('X');
            Y = gcs.pauli('Y');
            I = eye(2);
            target = Hex * kron(Y, I) - kron(Y, I) * Hex;

            testCase.verifyEqual(HtildeEx, target, 'AbsTol', 1e-12);
            testCase.verifyEqual(kron(X, I) * kron(Y, I) - kron(Y, I) * kron(X, I), ...
                2i * kron(gcs.pauli('Z'), I), 'AbsTol', 1e-12);
        end

        function testRotationDecomposition(testCase)
            rng(11);
            y = randn(4, 3) * 0.3;
            R = gcs.private.computeRotationMatrices(y);
            basis = gcs.pauli();
            spherical = gcs.sphericalBasis().operators;
            cart = cat(3, basis.X, basis.Y, basis.Z);

            for n = 1:size(y, 1)
                u = expm(-1i * (y(n, 1) * basis.X + y(n, 2) * basis.Y + y(n, 3) * basis.Z));
                for a = 1:3
                    lhs = u' * cart(:, :, a) * u;
                    rhs = zeros(2);
                    for alpha = 1:3
                        rhs = rhs + R(n, a, alpha) * spherical(:, :, alpha);
                    end
                    testCase.verifyEqual(lhs, rhs, 'AbsTol', 1e-12);
                end
            end
        end
    end
end
