classdef TestOptimize < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addRootPath(~)
            addpath(fileparts(fileparts(mfilename('fullpath'))));
        end
    end

    methods (Test)
        function testOptimizationLowersEnergy(testCase)
            [H, params0] = gcsTestProblem(4, 51);
            E0 = gcs.energy(params0, H);
            result = gcs.optimize(H, params0, struct( ...
                'Method', 'natural', ...
                'Metric', 'diag', ...
                'GradMode', 'cached', ...
                'MaxIter', 20, ...
                'Verbose', false));

            testCase.verifyLessThanOrEqual(result.energy, E0(1) + 1e-10);
        end

        function testQSKStyleSmoke(testCase)
            rng(52);
            N = 3;
            J = triu(randn(N) / sqrt(N), 1);
            J = J + J';
            Wzz = -J;
            H = gcs.makeHamiltonian(zeros(N), zeros(N), Wzz, -0.8 * ones(N, 1), zeros(N, 1), -0.1 * ones(N, 1));
            params0 = gcs.initParams(N, 'Mode', 'qskInspired', 'Seed', 53);
            E0 = gcs.energy(params0, H);
            result = gcs.optimize(H, params0, struct( ...
                'Method', 'natural', ...
                'Metric', 'diag', ...
                'GradMode', 'cached', ...
                'MaxIter', 25, ...
                'Verbose', false));

            Hfull = full(gcs.exactHamiltonian(H));
            Eg = min(eig(Hfull));
            testCase.verifyLessThanOrEqual(result.energy, E0(1) + 1e-10);
            testCase.verifyLessThanOrEqual(result.energy, Eg + 0.75);
        end

        function testFullMetricOptimizationSmoke(testCase)
            [H, params0] = gcsTestProblem(3, 54);
            E0 = gcs.energy(params0, H);
            result = gcs.optimize(H, params0, struct( ...
                'Method', 'natural', ...
                'Metric', 'full', ...
                'GradMode', 'cached', ...
                'MaxIter', 5, ...
                'Verbose', false));

            testCase.verifyLessThanOrEqual(result.energy, E0(1) + 1e-10);
        end
    end
end
