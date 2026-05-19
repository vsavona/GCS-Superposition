classdef TestInitParams < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addRootPath(~)
            addpath(fileparts(fileparts(mfilename('fullpath'))));
        end
    end

    methods (Test)
        function testStandardFormInput(testCase)
            N = 4;
            x0 = (1:N).';
            M0 = [ ...
                9, 1, 2, 3; ...
                4, 8, 5, 6; ...
                7, 8, 7, 9; ...
                1, 2, 3, 6];
            y0 = reshape(1:(3 * N), [N, 3]);

            params = gcs.initParams(N, 'StandardForm', {x0, M0, y0});

            testCase.verifyEqual(params.x, x0);
            testCase.verifyEqual(params.y, y0);
            testCase.verifyEqual(params.M, gcs.private.enforceSymmetricZeroDiag(M0));
            testCase.verifyEqual(diag(params.M), zeros(N, 1), 'AbsTol', 1e-14);
            testCase.verifyEqual(params.M, params.M.', 'AbsTol', 1e-14);
        end
    end
end
