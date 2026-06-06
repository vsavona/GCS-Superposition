classdef TestSuperposition < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addRootPath(~)
            addpath(fileparts(fileparts(mfilename('fullpath'))));
        end
    end

    methods (Test)
        function testNsOneRegression(testCase)
            [H, oldParams] = gcsTestProblem(3, 111);
            params = gcs.initSuperpositionParams(3, 1, 'FromSingleBranch', oldParams);

            Eold = gcs.energy(oldParams, H);
            [Enew, cache] = gcs.superpositionEnergy(params, H);
            testCase.verifyEqual(Enew, Eold(1), 'AbsTol', 1e-12);

            gold = gcs.gradient(oldParams, H);
            gnew = gcs.superpositionGradient(params, H, struct('Cache', cache));
            testCase.verifyEqual(gnew.theta(:), gold.x(:), 'AbsTol', 1e-10);
            testCase.verifyEqual(gnew.y(:), gold.y(:), 'AbsTol', 1e-10);
            testCase.verifyEqual(gnew.M(:), gold.M(:), 'AbsTol', 1e-10);

            Gold = full(gcs.qgt(oldParams, struct('Metric', 'blockdiag', 'ReturnAs', 'matrix')));
            Gnew = full(gcs.superpositionQGT(params, struct('Metric', 'blockdiag', 'ReturnAs', 'matrix', 'Cache', cache)));
            N = numel(oldParams.x);
            oldIdx = [1:N, N + (1:(3 * N)), N + 3 * N + (1:(N * (N - 1) / 2))];
            newIdx = [1:N, 2 * N + (1:(3 * N)), 2 * N + 3 * N + (1:(N * (N - 1) / 2))];
            testCase.verifyEqual(Gnew(newIdx, newIdx), Gold(oldIdx, oldIdx), 'AbsTol', 1e-10);

            solverOld = gcs.qgt(oldParams, struct('Metric', 'blockdiag', 'ReturnAs', 'solver', 'Damping', 1e-6));
            solverNew = gcs.superpositionQGT(params, struct( ...
                'Metric', 'blockdiag', 'ReturnAs', 'solver', 'Damping', 1e-6, 'Cache', cache));
            stepOld = solverOld(gold);
            stepNew = solverNew(gnew);
            testCase.verifyEqual(stepNew.theta(:), stepOld.x(:), 'AbsTol', 1e-8);
            testCase.verifyEqual(stepNew.y(:), stepOld.y(:), 'AbsTol', 1e-8);
            testCase.verifyEqual(stepNew.M(:), stepOld.M(:), 'AbsTol', 1e-8);
        end

        function testHermiticityAndGram(testCase)
            [H, params] = superpositionProblem(4, 3, 121);
            [Hmat, S] = gcs.superpositionMatrices(params, H);
            testCase.verifyLessThan(norm(Hmat - Hmat', 'fro') / max(1, norm(Hmat, 'fro')), 1e-12);
            testCase.verifyLessThan(norm(S - S', 'fro') / max(1, norm(S, 'fro')), 1e-12);
            testCase.verifyEqual(diag(S), ones(3, 1), 'AbsTol', 1e-12);
        end

        function testAmplitudeUpdateDoesNotIncreaseRayleighQuotient(testCase)
            [H, params] = superpositionProblem(4, 3, 131);
            E0 = gcs.superpositionEnergy(params, H);
            [Hmat, S] = gcs.superpositionMatrices(params, H);
            c = gcs.solveSuperpositionAmplitudes(Hmat, S);
            params.c = c;
            E1 = gcs.superpositionEnergy(params, H);
            testCase.verifyLessThanOrEqual(E1, E0 + 1e-11);
            testCase.verifyEqual(real(c' * S * c), 1, 'AbsTol', 1e-11);
        end

        function testFiniteDifferenceGradient(testCase)
            [H, params] = superpositionProblem(2, 2, 141);
            [Hmat, S] = gcs.superpositionMatrices(params, H);
            params.c = gcs.solveSuperpositionAmplitudes(Hmat, S);

            grad = gcs.superpositionGradient(params, H);
            gradVec = gcs.packSuperpositionParams(struct( ...
                'theta', grad.theta, 'phi', grad.phi, 'c', params.c, ...
                'y', grad.y, 'M', grad.M));
            q = gcs.packSuperpositionParams(params);
            idx = unique([1, 2, numel(params.theta) + 1, ...
                2 * numel(params.theta) + 1, numel(q)]);
            fd = zeros(numel(idx), 1);
            h = 1e-6;
            for k = 1:numel(idx)
                qp = q;
                qm = q;
                qp(idx(k)) = qp(idx(k)) + h;
                qm(idx(k)) = qm(idx(k)) - h;
                pp = gcs.unpackSuperpositionParams(qp, params);
                pm = gcs.unpackSuperpositionParams(qm, params);
                fd(k) = (gcs.superpositionEnergy(pp, H) - gcs.superpositionEnergy(pm, H)) / (2 * h);
            end
            testCase.verifyEqual(gradVec(idx), fd, 'AbsTol', 2e-5);
        end

        function testSmallExactHilbertSpaceMatrices(testCase)
            [H, params] = superpositionProblem(3, 2, 151);
            [Hmat, S, cache] = gcs.superpositionMatrices(params, H);
            [Hexact, Sexact] = exactBranchMatrices(params, H);
            testCase.verifyEqual(S, Sexact, 'AbsTol', 1e-12);
            testCase.verifyEqual(Hmat, Hexact, 'AbsTol', 1e-10);

            E = gcs.superpositionEnergy(params, H, struct('Cache', cache));
            c = params.c;
            Eexact = real(c' * Hexact * c) / real(c' * Sexact * c);
            testCase.verifyEqual(E, Eexact, 'AbsTol', 1e-10);

            G = full(gcs.superpositionQGT(params, struct('Metric', 'full', 'ReturnAs', 'matrix', 'Cache', cache)));
            testCase.verifyLessThan(norm(G - G.', 'fro'), 1e-10);
            ev = eig((G + G.') / 2);
            testCase.verifyGreaterThanOrEqual(min(ev), -1e-8);
        end

        function testPerformanceScaling(testCase)
            threshold = str2double(getenv('GCS_SUPERPOSITION_PERF_THRESHOLD'));
            if isnan(threshold) || threshold <= 0
                threshold = 80;
            end

            N = 3;
            times = zeros(4, 1);
            for ns = 1:4
                [H, params] = superpositionProblem(N, ns, 160 + ns);
                f = @() oneEval(H, params);
                f();
                times(ns) = timeit(f);
            end
            scaled = times ./ ((1:4).' .^ 2);
            testCase.verifyLessThanOrEqual(max(scaled) / max(min(scaled), eps), threshold);
        end

        function testHotStopCompletesCurrentOuterIteration(testCase)
            [H, params] = superpositionProblem(3, 2, 171);
            [Hmat, S] = gcs.superpositionMatrices(params, H);
            params.c = gcs.solveSuperpositionAmplitudes(Hmat, S);

            result = gcs.optimizeSuperposition(H, params, struct( ...
                'nOuter', 5, ...
                'nNG', 3, ...
                'eta', 1e-3, ...
                'metricMode', 'diag', ...
                'lineSearch', false, ...
                'verbose', false, ...
                'hotStopPollFcn', @hotStopAfterFirstInner));

            testCase.verifyEqual(result.exitFlag, "hotStop");
            testCase.verifyEqual(height(result.history), 1);
            testCase.verifyFalse(isnan(result.history.amplitudeEnergy(1)));
        end

        function testPinvSolverMatchesMoorePenroseDirection(testCase)
            [H, params] = superpositionProblem(3, 2, 181);
            [~, cache] = gcs.superpositionEnergy(params, H);
            grad = gcs.superpositionGradient(params, H, struct('Cache', cache));
            G = full(gcs.superpositionQGT(params, struct( ...
                'Metric', 'full', 'ReturnAs', 'matrix', 'Damping', 0, 'Cache', cache)));

            solver = gcs.superpositionQGT(params, struct( ...
                'Metric', 'full', ...
                'ReturnAs', 'solver', ...
                'SolveMethod', 'pinv', ...
                'Damping', 1e3, ...
                'Cache', cache));
            step = solver(grad);

            gradVec = gcs.packSuperpositionParams(struct( ...
                'theta', grad.theta, 'phi', grad.phi, 'c', params.c, ...
                'y', grad.y, 'M', grad.M));
            expected = -pinv(G) * gradVec;
            testCase.verifyEqual(gcs.packSuperpositionParams(step), expected, 'AbsTol', 1e-9);
        end

        function testLineSearchFixedCMatchesDefault(testCase)
            [H, params] = superpositionProblem(3, 2, 191);
            opts = struct( ...
                'nOuter', 2, ...
                'nNG', 1, ...
                'eta', 1e-3, ...
                'metricMode', 'diag', ...
                'lineSearch', true, ...
                'verbose', false);

            resultDefault = gcs.optimizeSuperposition(H, params, opts);
            opts.lineSearchObjective = 'fixedC';
            resultFixed = gcs.optimizeSuperposition(H, params, opts);

            testCase.verifyEqual(resultFixed.energy, resultDefault.energy, 'AbsTol', 1e-12);
            testCase.verifyEqual(gcs.packSuperpositionParams(resultFixed.params), ...
                gcs.packSuperpositionParams(resultDefault.params), 'AbsTol', 1e-12);
            testCase.verifyEqual(resultFixed.params.c, resultDefault.params.c, 'AbsTol', 1e-12);
        end

        function testProfiledCLineSearchNonIncreasingProfiledEnergy(testCase)
            [H, params] = superpositionProblem(3, 2, 201);
            [Hmat, S] = gcs.superpositionMatrices(params, H);
            params.c = gcs.solveSuperpositionAmplitudes(Hmat, S);

            result = gcs.optimizeSuperposition(H, params, struct( ...
                'nOuter', 3, ...
                'nNG', 1, ...
                'eta', 1e-3, ...
                'metricMode', 'diag', ...
                'lineSearchObjective', 'profiledC', ...
                'lineSearch', true, ...
                'verbose', false));

            energies = result.history.energy;
            testCase.verifyLessThanOrEqual(max(diff(energies)), 1e-10);
            testCase.verifyGreaterThanOrEqual(min(result.history.lineSearchEigenSolves), 1);
            testCase.verifyEqual(result.history.amplitudeSolveCount, zeros(height(result.history), 1));
        end

        function testProfiledCRejectsSingularGramWithoutChangingState(testCase)
            [H, params] = superpositionProblem(3, 2, 211);
            params.theta(2, :) = params.theta(1, :);
            params.phi(2, :) = params.phi(1, :);
            params.c = [1; 0];
            params0 = params;

            result = gcs.optimizeSuperposition(H, params, struct( ...
                'nOuter', 1, ...
                'nNG', 1, ...
                'eta', 1e-3, ...
                'metricMode', 'diag', ...
                'lineSearchObjective', 'profiledC', ...
                'lineSearch', true, ...
                'verbose', false));

            testCase.verifyEqual(result.exitFlag, "lineSearchFailed");
            testCase.verifyEqual(gcs.packSuperpositionParams(result.params), ...
                gcs.packSuperpositionParams(params0), 'AbsTol', 1e-12);
            testCase.verifyEqual(result.params.c, params0.c, 'AbsTol', 1e-12);
        end

        function testAcceptedProfiledCStepStoresEigenvector(testCase)
            [H, params] = superpositionProblem(3, 2, 221);
            opts = struct( ...
                'nOuter', 1, ...
                'nNG', 1, ...
                'eta', 1e-3, ...
                'metricMode', 'diag', ...
                'lineSearchObjective', 'profiledC', ...
                'lineSearch', false, ...
                'verbose', true);
            logText = evalc('result = gcs.optimizeSuperposition(H, params, opts);');

            [Hmat, S] = gcs.superpositionMatrices(result.params, H);
            c = result.params.c;
            E = result.energy;
            residual = norm(Hmat * c - E * S * c) / max(1, norm(Hmat * c));
            testCase.verifyLessThan(residual, 1e-8);
            testCase.verifyEqual(real(c' * S * c), 1, 'AbsTol', 1e-10);
            testCase.verifyEqual(result.history.amplitudeSolveCount(1), 0);
            testCase.verifyFalse(contains(logText, 'step=linear'));
        end

        function testProfiledCProfilesInitialCoefficientsWithoutLinearStep(testCase)
            [H, params] = superpositionProblem(3, 3, 231);
            [Hmat, S] = gcs.superpositionMatrices(params, H);
            [cExpected, eExpected] = gcs.solveSuperpositionAmplitudes(Hmat, S);

            result = gcs.optimizeSuperposition(H, params, struct( ...
                'nOuter', 1, ...
                'nNG', 0, ...
                'lineSearchObjective', 'profiledC', ...
                'verbose', false));

            testCase.verifyEqual(result.energy, eExpected, 'AbsTol', 1e-10);
            testCase.verifyEqual(result.params.c, cExpected, 'AbsTol', 1e-10);
            testCase.verifyEqual(result.history.amplitudeSolveCount(1), 0);
            testCase.verifyGreaterThanOrEqual(result.history.lineSearchEigenSolves(1), 1);
        end

        function testProfiledCLineSearchObjectiveIncludesBarrier(testCase)
            [H, params] = superpositionProblem(3, 3, 241);
            kappa = 0.2;
            result = gcs.optimizeSuperposition(H, params, struct( ...
                'nOuter', 1, ...
                'nNG', 0, ...
                'lineSearchObjective', 'profiledC', ...
                'barrierKappa', kappa, ...
                'verbose', false));

            [~, S] = gcs.superpositionMatrices(result.params, H);
            [L, p] = chol(0.5 * (S + S'), 'lower');
            testCase.assertEqual(p, 0);
            logdetS = 2 * sum(log(real(diag(L))));
            testCase.verifyEqual(result.history.objective(1), ...
                result.energy - kappa * logdetS, 'AbsTol', 1e-10);
        end

        function testProfiledCBarrierObjectiveFollowsSchedule(testCase)
            [H, params] = superpositionProblem(3, 3, 251);
            schedule = [0.2, 0.05];
            result = gcs.optimizeSuperposition(H, params, struct( ...
                'nOuter', 2, ...
                'nNG', 0, ...
                'lineSearchObjective', 'profiledC', ...
                'barrierSchedule', schedule, ...
                'verbose', false));

            [~, S] = gcs.superpositionMatrices(result.params, H);
            [L, p] = chol(0.5 * (S + S'), 'lower');
            testCase.assertEqual(p, 0);
            logdetS = 2 * sum(log(real(diag(L))));

            testCase.verifyEqual(result.history.objective(1), ...
                result.history.energy(1) - schedule(1) * logdetS, 'AbsTol', 1e-10);
            testCase.verifyEqual(result.history.objective(2), ...
                result.history.energy(2) - schedule(2) * logdetS, 'AbsTol', 1e-10);
        end
    end
end

function tf = hotStopAfterFirstInner(state)
tf = state.outer == 1 && state.inner == 1 && state.phase == "afterNonlinear";
end

function [H, params] = superpositionProblem(N, ns, seed)
rng(seed);
Wxx = randn(N);
Wyy = randn(N);
Wzz = randn(N);
Wxx = triu(Wxx, 1) + triu(Wxx, 1)';
Wyy = triu(Wyy, 1) + triu(Wyy, 1)';
Wzz = triu(Wzz, 1) + triu(Wzz, 1)';
H = gcs.makeHamiltonian(Wxx, Wyy, Wzz, randn(N, 1), randn(N, 1), randn(N, 1));
params = gcs.initSuperpositionParams(N, ns, 'Mode', 'productrandom', 'Seed', seed + 1);
params.y = 0.2 * randn(N, 3);
A = 0.2 * randn(N);
params.M = gcs.private.enforceSymmetricZeroDiag(0.5 * (A + A'));
end

function oneEval(H, params)
[~, cache] = gcs.superpositionEnergy(params, H);
gcs.superpositionGradient(params, H, struct('Cache', cache));
gcs.superpositionQGT(params, struct('Metric', 'diag', 'ReturnAs', 'matrix', 'Cache', cache));
end

function [Hmat, S] = exactBranchMatrices(params, H)
ns = size(params.theta, 1);
states = cell(ns, 1);
for s = 1:ns
    states{s} = exactBranchState(params, s);
end
Hfull = full(gcs.exactHamiltonian(H));
Hmat = complex(zeros(ns));
S = complex(zeros(ns));
for s = 1:ns
    for t = 1:ns
        Hmat(s, t) = states{s}' * Hfull * states{t};
        S(s, t) = exactProductBranch(params, s)' * exactProductBranch(params, t);
    end
end
Hmat = 0.5 * (Hmat + Hmat');
S = 0.5 * (S + S');
end

function vec = exactProductBranch(params, s)
local = [cos(params.theta(s, 1)); exp(1i * params.phi(s, 1)) * sin(params.theta(s, 1))];
vec = local;
for k = 2:size(params.theta, 2)
    local = [cos(params.theta(s, k)); exp(1i * params.phi(s, k)) * sin(params.theta(s, k))];
    vec = kron(vec, local);
end
end

function psi = exactBranchState(params, s)
N = size(params.theta, 2);
psi = exactProductBranch(params, s);
dim = numel(psi);
phase = zeros(dim, 1);
for idx = 1:dim
    bits = dec2bin(idx - 1, N) - '0';
    z = 1 - 2 * bits(:);
    phase(idx) = exp(-1i / 4 * 0.5 * z.' * params.M * z);
end
psi = phase .* psi;

basis = gcs.pauli();
U = 1;
for n = 1:N
    u = expm(-1i * (params.y(n, 1) * basis.X + params.y(n, 2) * basis.Y + params.y(n, 3) * basis.Z));
    U = kron(U, u);
end
psi = U * psi;
end
