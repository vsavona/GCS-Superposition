classdef TestPerformance < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addRootPath(~)
            addpath(fileparts(fileparts(mfilename('fullpath'))));
        end
    end

    methods (Test, TestTags = {'Long'})
        function testLargeNNoHilbertAllocation(testCase)
            runLong = strcmpi(getenv('GCS_RUN_LONG_TESTS'), '1');
            testCase.assumeTrue(runLong, 'Set GCS_RUN_LONG_TESTS=1 to run this optional long test.');

            rng(61);
            N = 100;
            J = triu(randn(N) / sqrt(N), 1);
            J = J + J';
            H = gcs.makeHamiltonian(zeros(N), zeros(N), -J, -ones(N, 1), zeros(N, 1), zeros(N, 1));
            params = gcs.initParams(N, 'Mode', 'qskInspired', 'Seed', 62);

            [~, cache] = gcs.energy(params, H);
            gcs.gradient(params, H, struct('Mode', 'cached'));

            testCase.verifyLessThan(numel(cache.phi), 2 * N + 1);
            testCase.verifyLessThan(numel(cache.twoRaw), 9 * N * N + 1);
        end
    end
end
