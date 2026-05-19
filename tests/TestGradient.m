classdef TestGradient < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addRootPath(~)
            addpath(fileparts(fileparts(mfilename('fullpath'))));
        end
    end

    methods (Test)
        function testSafeAndCachedGradientsMatchFiniteDifferences(testCase)
            [H, params] = gcsTestProblem(3, 31);
            params.y = 0.2 * randn(3, 3);

            [gSafe, ~] = gcs.gradient(params, H, struct('Mode', 'safe'));
            [gLegacy, ~] = gcs.gradient(params, H, struct('Mode', 'cached', 'Backend', 'legacy'));
            [gCached, ~] = gcs.gradient(params, H, struct('Mode', 'cached', 'Backend', 'optimized'));
            testCase.verifyEqual(gcs.packParams(gLegacy), gcs.packParams(gSafe), 'AbsTol', 1e-10);
            testCase.verifyEqual(gcs.packParams(gCached), gcs.packParams(gLegacy), 'AbsTol', 1e-10);

            theta = gcs.packParams(params);
            fd = zeros(size(theta));
            h = 1e-6;
            for k = 1:numel(theta)
                tp = theta;
                tm = theta;
                tp(k) = tp(k) + h;
                tm(k) = tm(k) - h;
                Ep = gcs.energy(gcs.unpackParams(tp, numel(params.x)), H);
                Em = gcs.energy(gcs.unpackParams(tm, numel(params.x)), H);
                fd(k) = (Ep(1) - Em(1)) / (2 * h);
            end

            testCase.verifyEqual(gcs.packParams(gCached), fd, 'AbsTol', 2e-5);
        end
    end
end
