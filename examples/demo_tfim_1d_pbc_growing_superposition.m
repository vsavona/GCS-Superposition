addpath(fileparts(fileparts(mfilename('fullpath'))));

% Iteratively grow a superposition GCS ansatz by adding one product branch at
% a time. Replace this problem-definition block with any Hamiltonian accepted
% by gcs.makeHamiltonian.

rng(5);
N = 16;
nsMax = 8;
J = 1;
h = 0.99;

W_xx = zeros(N);
W_yy = zeros(N);
W_zz = zeros(N);
for n = 1:(N - 1)
    W_zz(n, n + 1) = J;
end
W_zz(1, N) = J;

h_x = h * ones(N, 1);
h_y = zeros(N, 1);
h_z = zeros(N, 1);
H = gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z);

% Growth and optimization controls.
smallCoeff = 1e-2;
newThetaScale = 5e-2;
newPhiScale = 5e-2;
nOuterSchedule = [40, 30, 10, 10, 10, 10, 10, 10];
nNGSchedule = 10 .* ones(1,nsMax);

opt = struct( ...
    "nOuter", nOuterSchedule(1), ...
    "nNG", nNGSchedule(1), ...
    "eta", 0.05, ...
    "metricMode", "full", ...
    "metricRegularization", 1e-7, ...
    "gramTolerance", 1e-10, ...
    "lineSearch", true, ...
    "barrierKappa", 1e-2, ...
    "barrierSchedule", [], ...
    "hotStop", true, ...
    "hotStopKey", "q", ...
    "verbose", true);

results = cell(nsMax, 1);
initialEnergy = nan(nsMax, 1);
optimizedEnergy = nan(nsMax, 1);
lastNs = 0;

fprintf("\nGrowing superposition GCS from ns=1 to ns=%d\n", nsMax);

params = initialSingleBranchParams(N);
for ns = 1:nsMax
    if ns > 1
        params = addSmallBranch(results{ns - 1}.params, smallCoeff, ...
            newThetaScale, newPhiScale);
    end

    initialEnergy(ns) = gcs.superpositionEnergy(params, H);
    fprintf("\n=== Optimizing ns=%d ===\n", ns);
    fprintf("Initial energy for ns=%d: %.12f\n", ns, initialEnergy(ns));

    optNs = opt;
    optNs.nOuter = scheduleValue(nOuterSchedule, ns);
    optNs.nNG = scheduleValue(nNGSchedule, ns);
    fprintf("Schedule for ns=%d: nOuter=%d, nNG=%d\n", ns, optNs.nOuter, optNs.nNG);

    results{ns} = gcs.optimizeSuperposition(H, params, optNs);
    optimizedEnergy(ns) = results{ns}.energy;
    lastNs = ns;

    fprintf("Optimized energy for ns=%d: %.12f\n", ns, optimizedEnergy(ns));
    if results{ns}.exitFlag == "hotStop"
        fprintf("Hot-stop requested at ns=%d. Continuing growth from the returned parameters.\n", ns);
    end
end

fprintf("\nGrowth summary\n");
fprintf(" ns        initial E          optimized E        improvement\n");
for ns = 1:lastNs
    fprintf("%3d  % .12f  % .12f  % .3e\n", ns, initialEnergy(ns), ...
        optimizedEnergy(ns), optimizedEnergy(ns) - initialEnergy(ns));
end

if N <= 16
    Hfull = gcs.exactHamiltonian(H);
    exactGround = eigs(Hfull, 1, 'smallestreal');
    fprintf("\nExact ground energy: %.12f\n", exactGround);
    fprintf("Final error        : %.3e\n", optimizedEnergy(lastNs) - exactGround);
end

figure("Color", "w");
plot(1:lastNs, optimizedEnergy(1:lastNs), "o-", "LineWidth", 1.5);
xlabel("Number of branches n_s");
ylabel("Optimized energy");
title(sprintf("Growing superposition GCS 1D TFIM PBC (N=%d)", N));
grid on;

function params = initialSingleBranchParams(N)
theta = -pi / 4 * ones(1, N) + 0.01 * randn(1, N);
phi = 0.01 * randn(1, N);
y = 0.001 * randn(N, 3);
M = 0.001 * triu(randn(N), 1);
M = M + M.';

params = gcs.initSuperpositionParams(N, 1, ...
    "Theta", theta, ...
    "Phi", phi, ...
    "c", 1, ...
    "y", y, ...
    "M", M);
end

function value = scheduleValue(schedule, ns)
if isscalar(schedule)
    value = schedule;
else
    value = schedule(min(ns, numel(schedule)));
end
end

function params = addSmallBranch(prevParams, smallCoeff, thetaScale, phiScale)
[nsOld, N] = size(prevParams.theta);
nsNew = nsOld + 1;

theta = zeros(nsNew, N);
phi = zeros(nsNew, N);
theta(1:nsOld, :) = prevParams.theta;
phi(1:nsOld, :) = prevParams.phi;
theta(nsNew, :) = thetaScale * randn(1, N);
phi(nsNew, :) = phiScale * randn(1, N);

oldCoeff = prevParams.c(:);
oldCoeff = oldCoeff / max(norm(oldCoeff), eps);
c = [sqrt(max(0, 1 - smallCoeff ^ 2)) * oldCoeff; smallCoeff];

params = gcs.initSuperpositionParams(N, nsNew, ...
    "Theta", theta, ...
    "Phi", phi, ...
    "c", c, ...
    "y", prevParams.y, ...
    "M", prevParams.M);
end
