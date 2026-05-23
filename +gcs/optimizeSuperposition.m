function result = optimizeSuperposition(H, params0, opts)
%GCS.OPTIMIZESUPERPOSITION Alternating nonlinear/amplitude optimization.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(defaultSuperpositionOptimizeOptions(), opts);
hotStop = createHotStopController(opts);
hotStopCleanup = onCleanup(@() cleanupHotStopController(hotStop));

params = params0;
gcs.private.assertValidSuperpositionParams(params);
params.M = gcs.private.enforceSymmetricZeroDiag(real(params.M));
params.theta = real(params.theta);
params.phi = real(params.phi);
params.y = real(params.y);
params.c = complex(params.c(:));

energyHist = nan(opts.nOuter, 1);
objectiveHist = nan(opts.nOuter, 1);
stepNormHist = nan(opts.nOuter, 1);
gradNormHist = nan(opts.nOuter, 1);
ampEnergyHist = nan(opts.nOuter, 1);
iterTimeHist = nan(opts.nOuter, 1);

exitFlag = "maxOuter";
message = "Maximum outer iterations reached.";
prevEnergy = nan;
hotStopRequested = false;

for outer = 1:opts.nOuter
    iterTimer = tic;
    currentBarrierKappa = barrierKappaForOuter(opts, outer);
    [objective, E, cache] = gcs.superpositionObjective(params, H, struct( ...
        "BarrierKappa", currentBarrierKappa, ...
        "GramTolerance", opts.gramTolerance, ...
        "useParallel", opts.useParallel));
    energyHist(outer) = E;
    objectiveHist(outer) = objective;
    totalStep = 0;
    lastGradNorm = nan;

    for inner = 1:opts.nNG
        [grad, E, cache] = gcs.superpositionGradient(params, H, struct( ...
            "Cache", cache, ...
            "BarrierKappa", currentBarrierKappa, ...
            "GramTolerance", opts.gramTolerance, ...
            "useParallel", opts.useParallel));
        gradVec = gcs.packSuperpositionParams(struct( ...
            "theta", grad.theta, "phi", grad.phi, "c", params.c, ...
            "y", grad.y, "M", grad.M));
        lastGradNorm = norm(gradVec);

        solver = gcs.superpositionQGT(params, struct( ...
            "Metric", opts.metricMode, ...
            "Damping", opts.metricRegularization, ...
            "ReturnAs", "solver", ...
            "Cache", cache, ...
            "useParallel", opts.useParallel));
        direction = solver(grad);
        directionVec = gcs.packSuperpositionParams(direction);

        stepScale = opts.eta;
        accepted = false;
        bestParams = params;
        bestObjective = objective;
        bestCache = cache;
        trials = 0;
        while true
            trials = trials + 1;
            candidate = applyNonlinearDirection(params, directionVec, stepScale);
            [trialObjective, ~, trialCache, info] = gcs.superpositionObjective(candidate, H, struct( ...
                "BarrierKappa", currentBarrierKappa, ...
                "GramTolerance", opts.gramTolerance, ...
                "useParallel", opts.useParallel));

            gramOk = isGramPositive(trialCache.S, opts.gramTolerance) && info.gramIsPD;
            if gramOk && (trialObjective <= objective || ~opts.lineSearch)
                accepted = true;
                bestParams = candidate;
                bestObjective = trialObjective;
                bestCache = trialCache;
                break;
            end

            if ~opts.lineSearch || stepScale <= opts.minEta
                break;
            end
            stepScale = stepScale * opts.lineSearchFactor;
        end

        if ~accepted
            exitFlag = "lineSearchFailed";
            message = "Backtracking line search failed during nonlinear update.";
            break;
        end

        stepNorm = norm(stepScale * directionVec);
        totalStep = totalStep + stepNorm;
        params = bestParams;
        objective = bestObjective;
        cache = bestCache;
        E = cache.energy;

        if opts.verbose
            logdetS = gramLogdet(cache.S, opts.gramTolerance);
            fprintf("outer=%4d  inner=%3d  step=nonlinear  E=% .12g  F=% .12g  logdetS=% .6e  |grad|=% .3e  |dq|=% .3e  eta=% .3e  trials=%d  t=% .3fs\n", ...
                outer, inner, E, objective, logdetS, lastGradNorm, stepNorm, stepScale, trials, toc(iterTimer));
        end

        if checkHotStopRequested(hotStop, outer, inner, "afterNonlinear")
            hotStopRequested = true;
            if opts.verbose
                fprintf("outer=%4d  inner=%3d  step=hot-stop   finishing current outer iteration before returning\n", ...
                    outer, inner);
            end
            break;
        end

        if stepNorm < opts.tolStep
            break;
        end
    end

    if exitFlag == "lineSearchFailed"
        stepNormHist(outer) = totalStep;
        gradNormHist(outer) = lastGradNorm;
        iterTimeHist(outer) = toc(iterTimer);
        break;
    end

    [Hmat, S, cache] = gcs.superpositionMatrices(params, H, struct( ...
        "Cache", cache, "useParallel", opts.useParallel));
    [cNew, ampEnergy] = gcs.solveSuperpositionAmplitudes(Hmat, S, struct( ...
        "GramTolerance", opts.gramTolerance));
    params.c = cNew;
    [E, cache] = gcs.superpositionEnergy(params, H);
    logdetS = gramLogdet(cache.S, opts.gramTolerance);
    linearObjective = E - currentBarrierKappa * logdetS;

    ampEnergyHist(outer) = ampEnergy;
    energyHist(outer) = E;
    objectiveHist(outer) = linearObjective;
    stepNormHist(outer) = totalStep;
    gradNormHist(outer) = lastGradNorm;
    iterTimeHist(outer) = toc(iterTimer);

    if opts.verbose
        fprintf("outer=%4d  inner=%3d  step=linear     E=% .12g  F=% .12g  logdetS=% .6e  Eamp=% .12g  |dq_total|=% .3e  t=% .3fs\n", ...
            outer, 0, E, linearObjective, logdetS, ampEnergy, totalStep, iterTimeHist(outer));
    end

    if hotStopRequested || checkHotStopRequested(hotStop, outer, 0, "afterLinear")
        exitFlag = "hotStop";
        message = "Hot-stop requested; returned after completing the current outer iteration.";
        break;
    end

    if ~isnan(prevEnergy) && abs(E - prevEnergy) < opts.tolEnergy && totalStep < opts.tolStep
        exitFlag = "converged";
        message = "Energy change and nonlinear update norm reached tolerances.";
        break;
    end
    prevEnergy = E;
end

used = ~isnan(energyHist);
history = table( ...
    (1:nnz(used)).', ...
    energyHist(used), ...
    objectiveHist(used), ...
    ampEnergyHist(used), ...
    gradNormHist(used), ...
    stepNormHist(used), ...
    iterTimeHist(used), ...
    'VariableNames', {'outer', 'energy', 'objective', 'amplitudeEnergy', ...
    'gradNorm', 'stepNorm', 'iterTime'});

result = struct();
result.params = params;
result.energy = gcs.superpositionEnergy(params, H);
result.energy = result.energy(1);
result.history = history;
result.exitFlag = exitFlag;
result.message = message;
result.optsUsed = opts;
end

function opts = defaultSuperpositionOptimizeOptions()
opts = struct();
opts.nOuter = 50;
opts.nNG = 1;
opts.eta = 0.1;
opts.metricMode = "diag";
opts.metricRegularization = 1e-6;
opts.gramTolerance = 1e-10;
opts.eigTolerance = 1e-10;
opts.lineSearch = true;
opts.lineSearchFactor = 0.5;
opts.minEta = 1e-8;
opts.barrierKappa = 0;
opts.barrierSchedule = [];
opts.tolEnergy = 1e-10;
opts.tolStep = 1e-8;
opts.verbose = true;
opts.hotStop = false;
opts.hotStopKey = "q";
opts.hotStopPollFcn = [];
opts.useParallel = false;
end

function hotStop = createHotStopController(opts)
hotStop = struct("enabled", false, "fig", [], "key", "", "pollFcn", []);
hotStop.pollFcn = opts.hotStopPollFcn;
hotStop.enabled = logical(opts.hotStop) || ~isempty(opts.hotStopPollFcn);
hotStop.key = lower(char(string(opts.hotStopKey)));

if ~logical(opts.hotStop)
    return;
end

try
    fig = figure( ...
        "Name", "GCS hot stop", ...
        "NumberTitle", "off", ...
        "MenuBar", "none", ...
        "ToolBar", "none", ...
        "Color", "w", ...
        "Units", "pixels", ...
        "Position", [100, 100, 420, 84], ...
        "HandleVisibility", "off", ...
        "IntegerHandle", "off", ...
        "KeyPressFcn", @(src, event) hotStopKeyPress(src, event, hotStop.key), ...
        "CloseRequestFcn", @(src, ~) setappdata(src, "gcsHotStopRequested", true));
    setappdata(fig, "gcsHotStopRequested", false);
    uicontrol(fig, ...
        "Style", "text", ...
        "Units", "normalized", ...
        "Position", [0.04, 0.18, 0.92, 0.64], ...
        "BackgroundColor", "w", ...
        "HorizontalAlignment", "left", ...
        "FontSize", 10, ...
        "String", sprintf("Press '%s' in this window to stop after the current nonlinear inner step. The current outer iteration will still finish its amplitude solve.", hotStop.key));
    drawnow;
    hotStop.fig = fig;
catch err
    warning("gcs:optimizeSuperposition:HotStopUnavailable", ...
        "Hot-stop key window could not be created (%s). Continuing without interactive hot-stop.", err.message);
    hotStop.enabled = ~isempty(hotStop.pollFcn);
end
end

function cleanupHotStopController(hotStop)
if isfield(hotStop, "fig") && ~isempty(hotStop.fig) && isvalid(hotStop.fig)
    delete(hotStop.fig);
end
end

function hotStopKeyPress(src, event, stopKey)
pressed = lower(string(event.Key));
character = lower(string(event.Character));
if stopKey == "any" || pressed == stopKey || character == stopKey
    setappdata(src, "gcsHotStopRequested", true);
end
end

function tf = checkHotStopRequested(hotStop, outer, inner, phase)
tf = false;
if ~hotStop.enabled
    return;
end

state = struct("outer", outer, "inner", inner, "phase", string(phase));
if ~isempty(hotStop.pollFcn)
    tf = logical(hotStop.pollFcn(state));
end

if ~tf && ~isempty(hotStop.fig) && isvalid(hotStop.fig)
    drawnow limitrate;
    tf = logical(getappdata(hotStop.fig, "gcsHotStopRequested"));
end
end

function kappa = barrierKappaForOuter(opts, outer)
schedule = opts.barrierSchedule;
if isempty(schedule)
    kappa = opts.barrierKappa;
elseif isa(schedule, "function_handle")
    kappa = schedule(outer, opts.barrierKappa);
elseif isnumeric(schedule)
    if isscalar(schedule)
        kappa = schedule;
    else
        kappa = schedule(min(outer, numel(schedule)));
    end
else
    error("gcs:optimizeSuperposition:InvalidBarrierSchedule", ...
        "barrierSchedule must be empty, numeric, or a function handle.");
end
end

function paramsOut = applyNonlinearDirection(params, directionVec, scale)
q = gcs.packSuperpositionParams(params);
paramsOut = gcs.unpackSuperpositionParams(q + scale * directionVec, params);
paramsOut.c = params.c;
paramsOut.M = gcs.private.enforceSymmetricZeroDiag(real(paramsOut.M));
end

function tf = isGramPositive(S, tol)
[L, p] = chol(0.5 * (S + S'), "lower");
tf = p == 0 && min(real(diag(L))) > tol;
end

function logdetS = gramLogdet(S, tol)
[L, p] = chol(0.5 * (S + S'), "lower");
if p ~= 0 || min(real(diag(L))) <= tol
    logdetS = -inf;
else
    logdetS = 2 * sum(log(real(diag(L))));
end
end
