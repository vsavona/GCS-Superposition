classdef TestQGT < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addRootPath(~)
            addpath(fileparts(fileparts(mfilename('fullpath'))));
        end
    end

    methods (Test)
        function testPairIndexOrderMatchesPackedUpperTriangle(testCase)
            N = 5;
            pairData = gcs.private.buildPairIndexData(N);
            M = reshape(1:(N * N), [N, N]);
            packed = gcs.private.packUpperTriangle(M, N);
            indexed = zeros(size(packed));
            for k = 1:numel(packed)
                indexed(k) = M(pairData.pairs(k, 1), pairData.pairs(k, 2));
            end

            testCase.verifyEqual(indexed, packed);
        end

        function testDiagAndBlockdiagAgainstExactTangents(testCase)
            [~, params] = gcsTestProblem(4, 41);
            Gexact = gcsExactMetric(params);
            Gdiag = full(gcs.qgt(params, struct('Metric', 'diag', 'ReturnAs', 'matrix')));
            Gblock = full(gcs.qgt(params, struct('Metric', 'blockdiag', 'ReturnAs', 'matrix')));
            Gfull = full(gcs.qgt(params, struct('Metric', 'full', 'ReturnAs', 'matrix')));

            N = numel(params.x);
            nx = N;
            ny = 3 * N;
            total = gcs.numParams(N);
            GblockExact = zeros(total, total);
            GblockExact(1:nx, 1:nx) = Gexact(1:nx, 1:nx);
            GblockExact(nx + (1:ny), nx + (1:ny)) = Gexact(nx + (1:ny), nx + (1:ny));
            GblockExact((nx + ny + 1):end, (nx + ny + 1):end) = Gexact((nx + ny + 1):end, (nx + ny + 1):end);

            testCase.verifyEqual(diag(Gdiag), diag(Gexact), 'AbsTol', 2e-6);
            testCase.verifyEqual(Gblock, GblockExact, 'AbsTol', 2e-6);
            testCase.verifyEqual(Gfull, Gexact, 'AbsTol', 2e-6);
            testCase.verifyEqual(Gblock, Gblock.', 'AbsTol', 1e-12);
            testCase.verifyEqual(Gfull, Gfull.', 'AbsTol', 1e-12);

            ev = eig((Gblock + Gblock.') / 2);
            testCase.verifyGreaterThanOrEqual(min(ev), -1e-9);
            ev = eig((Gfull + Gfull.') / 2);
            testCase.verifyGreaterThanOrEqual(min(ev), -1e-9);
        end

        function testBlockdiagParallelMatchesSerial(testCase)
            testCase.assumeTrue(gcs.private.isParallelAvailable(), ...
                'Parallel Computing Toolbox not available.');

            [~, params] = gcsTestProblem(4, 42);
            Gserial = full(gcs.qgt(params, struct('Metric', 'blockdiag', 'ReturnAs', 'matrix', 'UseParallel', false)));
            Gparallel = full(gcs.qgt(params, struct('Metric', 'blockdiag', 'ReturnAs', 'matrix', 'UseParallel', true)));

            testCase.verifyEqual(Gparallel, Gserial, 'AbsTol', 1e-12);
        end

        function testFullParallelMatchesSerial(testCase)
            testCase.assumeTrue(gcs.private.isParallelAvailable(), ...
                'Parallel Computing Toolbox not available.');

            [~, params] = gcsTestProblem(4, 43);
            Gserial = full(gcs.qgt(params, struct('Metric', 'full', 'ReturnAs', 'matrix', 'UseParallel', false)));
            Gparallel = full(gcs.qgt(params, struct('Metric', 'full', 'ReturnAs', 'matrix', 'UseParallel', true)));

            testCase.verifyEqual(Gparallel, Gserial, 'AbsTol', 1e-12);
        end

        function testPinvSolverMatchesMoorePenroseDirection(testCase)
            [H, params] = gcsTestProblem(3, 44);
            grad = gcs.gradient(params, H);
            G = full(gcs.qgt(params, struct( ...
                'Metric', 'full', 'ReturnAs', 'matrix', 'Damping', 0)));

            solver = gcs.qgt(params, struct( ...
                'Metric', 'full', ...
                'ReturnAs', 'solver', ...
                'SolveMethod', 'pinv', ...
                'Damping', 1e3));
            step = solver(grad);

            expected = -pinv(G) * gcs.packParams(grad);
            testCase.verifyEqual(gcs.packParams(step), expected, 'AbsTol', 1e-9);
        end
    end
end
