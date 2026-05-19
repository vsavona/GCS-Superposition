classdef TestPrimitives < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addRootPath(~)
            addpath(fileparts(fileparts(mfilename('fullpath'))));
        end
    end

    methods (Test)
        function testProductInnerAgainstExactKron(testCase)
            rng(12);
            N = 4;
            phiA = randn(N, 2) + 1i * randn(N, 2);
            phiB = randn(N, 2) + 1i * randn(N, 2);
            val = gcs.productInner(phiA, phiB);
            vecA = phiA(1, :).';
            vecB = phiB(1, :).';
            for n = 2:N
                vecA = kron(vecA, phiA(n, :).');
                vecB = kron(vecB, phiB(n, :).');
            end
            testCase.verifyEqual(val, vecA' * vecB, 'AbsTol', 1e-12);
        end

        function testApplyOalphaAgainstExactDiagonal(testCase)
            rng(13);
            N = 4;
            params = gcs.initParams(N, 'Mode', 'smallRandom', 'Seed', 14);
            params.M = gcs.private.enforceSymmetricZeroDiag(randn(N) / 4);
            phi = gcs.localPhi(params.x);
            m = 3;
            alpha = 1;
            phiOut = gcs.applyOalpha(phi, params.M, m, alpha);

            vec = phi(1, :).';
            vecOut = phiOut(1, :).';
            for n = 2:N
                vec = kron(vec, phi(n, :).');
                vecOut = kron(vecOut, phiOut(n, :).');
            end

            basis = gcs.pauli();
            O = 1;
            for n = 1:N
                theta = alpha * params.M(n, m) / 2;
                O = kron(O, expm(1i * theta * basis.Z));
            end
            testCase.verifyEqual(vecOut, O * vec, 'AbsTol', 1e-12);
        end

        function testApplySigmaLocalAndProductMatrixElement(testCase)
            rng(15);
            N = 3;
            phi = randn(N, 2) + 1i * randn(N, 2);
            phiOut = gcs.applySigmaLocal(phi, 2, -1);

            vec = phi(1, :).';
            vecOut = phiOut(1, :).';
            for n = 2:N
                vec = kron(vec, phi(n, :).');
                vecOut = kron(vecOut, phiOut(n, :).');
            end

            basis = gcs.pauli();
            op = kron(kron(eye(2), basis.sigmaMinus), eye(2));
            testCase.verifyEqual(vecOut, op * vec, 'AbsTol', 1e-12);

            phiBra = randn(N, 2) + 1i * randn(N, 2);
            phiKet = randn(N, 2) + 1i * randn(N, 2);
            localOps = struct('site', {1, 3}, 'matrix', {basis.X, basis.Z});
            val = gcs.productMatrixElement(phiBra, localOps, phiKet);

            vecBra = phiBra(1, :).';
            vecKet = phiKet(1, :).';
            for n = 2:N
                vecBra = kron(vecBra, phiBra(n, :).');
                vecKet = kron(vecKet, phiKet(n, :).');
            end
            bigOp = kron(kron(basis.X, eye(2)), basis.Z);
            testCase.verifyEqual(val, vecBra' * bigOp * vecKet, 'AbsTol', 1e-12);
        end
    end
end
