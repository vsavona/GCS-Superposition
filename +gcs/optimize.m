function result = optimize(H, params0, opts)
%GCS.OPTIMIZE Ground-state optimization by gradient or natural gradient descent.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(gcs.private.defaultOptimizeOptions(), opts);

params = params0;
params.M = gcs.private.enforceSymmetricZeroDiag(real(params.M));
params.x = real(params.x(:));
params.y = real(params.y);

maxIter = opts.MaxIter;
energyHist = nan(maxIter, 1);
dEHist = nan(maxIter, 1);
gradNormHist = nan(maxIter, 1);
stepNormHist = nan(maxIter, 1);
lrHist = nan(maxIter, 1);
trialHist = nan(maxIter, 1);
iterTimeHist = nan(maxIter, 1);

exitFlag = "maxIter";
message = "Maximum iterations reached.";
prevE = nan;

for iter = 1:maxIter
    iterTimer = tic;

    [grad, E, cache] = gcs.gradient(params, H, struct( ...
        "Mode", opts.GradMode, ...
        "Backend", opts.GradBackend, ...
        "UseParallel", opts.UseParallel));

    gradNorm = norm(gcs.packParams(grad));
    energyHist(iter) = E;
    gradNormHist(iter) = gradNorm;

    if gradNorm < opts.TolGrad
        exitFlag = "tolGrad";
        message = "Gradient norm reached TolGrad.";
        dEHist(iter) = 0;
        lrHist(iter) = 0;
        stepNormHist(iter) = 0;
        trialHist(iter) = 0;
        iterTimeHist(iter) = toc(iterTimer);
        if opts.Verbose
            fprintf("iter=%4d  E=% .12g  dE=% .3e  |grad|=% .3e  |step|=% .3e  lr=% .3e  trials=%d  t=% .3fs\n", ...
                iter, E, 0, gradNorm, 0, 0, 0, iterTimeHist(iter));
        end
        break;
    end

    switch lower(string(opts.Method))
        case "gd"
            direction = negateGrad(grad);
        case "natural"
            solver = gcs.qgt(params, struct( ...
                "Metric", opts.Metric, ...
                "Damping", opts.Damping, ...
                "SolveMethod", opts.SolveMethod, ...
                "ReturnAs", "solver", ...
                "Cache", cache, ...
                "UseParallel", opts.UseParallel));
            direction = solver(grad);
        otherwise
            error("gcs:optimize:UnknownMethod", ...
                "Unknown optimization method '%s'.", opts.Method);
    end

    stepNorm = norm(gcs.packParams(direction));
    stepNormHist(iter) = stepNorm;

    learningRate = opts.LearningRate;
    accepted = false;
    trials = 0;
    bestParams = params;
    bestEnergy = E;

    while true
        trials = trials + 1;
        candidate = applyDirection(params, direction, learningRate);
        Ecandidate = gcs.energy(candidate, H, struct("UseParallel", opts.UseParallel));
        Ecandidate = Ecandidate(1);

        if Ecandidate <= E || ~opts.LineSearch
            accepted = true;
            bestParams = candidate;
            bestEnergy = Ecandidate;
            break;
        end

        if learningRate <= opts.MinLearningRate || trials >= opts.MaxLineSearchTrials
            break;
        end
        learningRate = learningRate * opts.LineSearchFactor;
    end

    lrHist(iter) = learningRate;
    trialHist(iter) = trials;

    if ~accepted
        exitFlag = "lineSearchFailed";
        message = "Backtracking line search failed to find a lower energy.";
        dEHist(iter) = 0;
        iterTimeHist(iter) = toc(iterTimer);
        if opts.Verbose
            fprintf("iter=%4d  E=% .12g  dE=% .3e  |grad|=% .3e  |step|=% .3e  lr=% .3e  trials=%d  t=% .3fs\n", ...
                iter, E, 0, gradNorm, stepNorm, learningRate, trials, iterTimeHist(iter));
        end
        break;
    end

    params = bestParams;
    dE = bestEnergy - E;
    dEHist(iter) = dE;
    prevE = E;
    iterTimeHist(iter) = toc(iterTimer);

    if opts.Verbose
        fprintf("iter=%4d  E=% .12g  dE=% .3e  |grad|=% .3e  |step|=% .3e  lr=% .3e  trials=%d  t=% .3fs\n", ...
            iter, bestEnergy, dE, gradNorm, stepNorm, learningRate, trials, iterTimeHist(iter));
    end

    if abs(dE) < opts.TolEnergy
        exitFlag = "tolEnergy";
        message = "Energy change reached TolEnergy.";
        break;
    end
end

used = ~isnan(energyHist);
history = table( ...
    (1:nnz(used)).', ...
    energyHist(used), ...
    dEHist(used), ...
    gradNormHist(used), ...
    stepNormHist(used), ...
    lrHist(used), ...
    trialHist(used), ...
    iterTimeHist(used), ...
    'VariableNames', {'iter', 'energy', 'dE', 'gradNorm', 'stepNorm', 'learningRate', 'lineSearchTrials', 'iterTime'});

result = struct();
result.params = params;
result.energy = gcs.energy(params, H, struct("UseParallel", opts.UseParallel));
result.energy = result.energy(1);
result.history = history;
result.exitFlag = exitFlag;
result.message = message;
result.optsUsed = opts;
result.previousEnergy = prevE;
end

function direction = negateGrad(grad)
direction = struct("x", -grad.x, "y", -grad.y, "M", -grad.M);
direction.M = gcs.private.enforceSymmetricZeroDiag(direction.M);
end

function paramsOut = applyDirection(params, direction, lr)
theta = gcs.packParams(params) + lr * gcs.packParams(direction);
paramsOut = gcs.unpackParams(theta, numel(params.x));
paramsOut.x = real(paramsOut.x);
paramsOut.y = real(paramsOut.y);
paramsOut.M = gcs.private.enforceSymmetricZeroDiag(real(paramsOut.M));
end
