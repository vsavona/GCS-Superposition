classdef TestEnergy < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addRootPath(~)
            addpath(fileparts(fileparts(mfilename('fullpath'))));
        end
    end

    methods (Test)
        function testOneBodyHamiltonianMapping(testCase)
            N = 3;
            hx = [1.1; -0.2; 0.7];
            hy = [0.5; -0.4; 0.3];
            hz = [-0.6; 0.8; -0.9];
            H = gcs.makeHamiltonian(zeros(N), zeros(N), zeros(N), hx, hy, hz);

            testCase.verifyEqual(H.oneBody.site, [1; 2; 3; 1; 2; 3; 1; 2; 3]);
            testCase.verifyEqual(H.oneBody.op, uint8([1; 1; 1; 2; 2; 2; 3; 3; 3]));
            testCase.verifyEqual(H.oneBody.coeff, complex([hx; hy; hz]), 'AbsTol', 1e-14);

            basis = gcs.pauli();
            I = eye(2);
            Hmanual = ...
                hx(1) * kron(kron(basis.X, I), I) + ...
                hx(2) * kron(kron(I, basis.X), I) + ...
                hx(3) * kron(kron(I, I), basis.X) + ...
                hy(1) * kron(kron(basis.Y, I), I) + ...
                hy(2) * kron(kron(I, basis.Y), I) + ...
                hy(3) * kron(kron(I, I), basis.Y) + ...
                hz(1) * kron(kron(basis.Z, I), I) + ...
                hz(2) * kron(kron(I, basis.Z), I) + ...
                hz(3) * kron(kron(I, I), basis.Z);
            testCase.verifyEqual(full(gcs.exactHamiltonian(H)), Hmanual, 'AbsTol', 1e-12);
        end

        function testCacheIsNumericInMemoryArrays(testCase)
            [H, params] = gcsTestProblem(5, 25);
            [~, cache] = gcs.energy(params, H);

            testCase.verifyFalse(iscell(cache.oneRaw));
            testCase.verifyFalse(iscell(cache.twoRaw));
            testCase.verifySize(cache.oneRaw, [5, 3]);
            testCase.verifySize(cache.twoRaw, [5, 5, 3, 3]);
        end

        function testEnergyMatchesExact(testCase)
            seeds = [21, 22, 23];
            for idx = 1:numel(seeds)
                N = idx + 1;
                [H, params] = gcsTestProblem(N, seeds(idx));
                E = gcs.energy(params, H);
                E = E(1);
                psi = gcs.buildExactState(params);
                Hex = gcs.exactHamiltonian(H);
                testCase.verifyTrue(issparse(Hex));
                Eexact = real(psi' * (Hex * psi));
                testCase.verifyEqual(E, Eexact, 'AbsTol', 1e-10);
            end
        end

        function testObservablesMatchExact(testCase)
            [H, params] = gcsTestProblem(4, 24); %#ok<ASGLU>
            psi = gcs.buildExactState(params);
            basis = gcs.pauli();
            I = eye(2);

            X2 = kron(kron(I, basis.X), kron(I, I));
            valX2 = psi' * X2 * psi;
            testCase.verifyEqual(gcs.expectationOne(params, 2, 'X'), valX2, 'AbsTol', 1e-10);

            Z1X4 = kron(kron(basis.Z, I), kron(I, basis.X));
            valZ1X4 = psi' * Z1X4 * psi;
            testCase.verifyEqual(gcs.expectationTwo(params, 1, 'Z', 4, 'X'), valZ1X4, 'AbsTol', 1e-10);
        end
    end
end
