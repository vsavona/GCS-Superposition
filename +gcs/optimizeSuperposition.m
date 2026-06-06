function result = optimizeSuperposition(H, params0, opts)
%GCS.OPTIMIZESUPERPOSITION Alternating nonlinear/amplitude optimization.

if nargin < 3
    opts = struct();
end
opts = gcs.private.mergeOptions(defaultSuperpositionOptimizeOptions(), opts);
lineSearchObjective = normalizeLineSearchObjective(opts.lineSearchObjective);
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
lineSearchEigenSolveHist = nan(opts.nOuter, 1);
amplitudeSolveCountHist = nan(opts.nOuter, 1);

exitFlag = "maxOuter";
message = "Maximum outer iterations reached.";
prevEnergy = nan;
hotStopRequested = false;
coefficientsProfiledForCurrentQ = false;

for outer = 1:opts.nOuter
    iterTimer = tic;
    currentBarrierKappa = barrierKappaForOuter(opts, outer);
    totalStep = 0;
    lastGradNorm = nan;
    lineSearchEigenSolves = 0;
    [objective, E, cache] = gcs.superpositionObjective(params, H, struct( ...
        "BarrierKappa", currentBarrierKappa, ...
        "GramTolerance", opts.gramTolerance));
    if lineSearchObjective == "profiledc"
        if ~coefficientsProfiledForCurrentQ
            currentEval = evaluateLineSearchObjective(params, H, cache, ...
                lineSearchObjective, currentBarrierKappa, opts.gramTolerance);
            lineSearchEigenSolves = lineSearchEigenSolves + currentEval.info.eigSolves;
            if ~currentEval.ok
                exitFlag = "lineSearchFailed";
                message = "Profiled line-search objective could not be evaluated at the current nonlinear parameters.";
                energyHist(outer) = E;
                objectiveHist(outer) = objective;
                stepNormHist(outer) = totalStep;
                gradNormHist(outer) = lastGradNorm;
                iterTimeHist(outer) = toc(iterTimer);
                lineSearchEigenSolveHist(outer) = lineSearchEigenSolves;
                amplitudeSolveCountHist(outer) = 0;
                break;
            end
            params = currentEval.params;
            objective = currentEval.objective;
            cache = currentEval.cache;
            E = currentEval.energy;
            coefficientsProfiledForCurrentQ = true;
        else
            objective = profiledObjectiveValue(E, cache.S, currentBarrierKappa, opts.gramTolerance);
        end
    end
    energyHist(outer) = E;
    objectiveHist(outer) = objective;

    for inner = 1:opts.nNG
        [grad, E, cache] = gcs.superpositionGradient(params, H, struct( ...
            "Cache", cache, ...
            "BarrierKappa", currentBarrierKappa, ...
            "GramTolerance", opts.gramTolerance));
        gradVec = gcs.packSuperpositionParams(struct( ...
            "theta", grad.theta, "phi", grad.phi, "c", params.c, ...
            "y", grad.y, "M", grad.M));
        lastGradNorm = norm(gradVec);

        solver = gcs.superpositionQGT(params, struct( ...
            "Metric", opts.metricMode, ...
            "Damping", opts.metricRegularization, ...
            "SolveMethod", opts.metricSolveMethod, ...
            "ReturnAs", "solver", ...
            "Cache", cache));
        direction = solver(grad);
        directionVec = gcs.packSuperpositionParams(direction);

        stepScale = opts.eta;
        accepted = false;
        bestParams = params;
        bestObjective = objective;
        bestCache = cache;
        bestEnergy = E;
        bestLineSearchInfo = struct("fixedEnergy", E, "profiledEnergy", NaN, ...
            "eigSolves", 0, "minGramEigenvalue", NaN);
        trials = 0;

        referenceObjective = objective;
        % The profiled-c line search tests E_*(q)=min_c E(q,c). The fixed-c
        % gradient is a directional derivative of that profiled objective only
        % when the current amplitudes are already the Rayleigh-Ritz optimum,
        % which is the normal state after each accepted profiled step or outer
        % amplitude update.
        if opts.lineSearch && lineSearchObjective == "profiledc"
            if coefficientsProfiledForCurrentQ
                referenceObjective = objective;
            else
                currentEval = evaluateLineSearchObjective(params, H, cache, ...
                    lineSearchObjective, currentBarrierKappa, opts.gramTolerance);
                lineSearchEigenSolves = lineSearchEigenSolves + currentEval.info.eigSolves;
                if ~currentEval.ok
                    exitFlag = "lineSearchFailed";
                    message = "Profiled line-search objective could not be evaluated at the current nonlinear parameters.";
                    break;
                end
                referenceObjective = currentEval.objective;
            end
        end

        while true
            trials = trials + 1;
            candidate = applyNonlinearDirection(params, directionVec, stepScale);
            trialEval = evaluateLineSearchObjective(candidate, H, [], ...
                lineSearchObjective, currentBarrierKappa, opts.gramTolerance);
            lineSearchEigenSolves = lineSearchEigenSolves + trialEval.info.eigSolves;

            if trialEval.ok && (trialEval.objective <= referenceObjective || ~opts.lineSearch)
                accepted = true;
                bestParams = trialEval.params;
                bestObjective = trialEval.objective;
                bestCache = trialEval.cache;
                bestEnergy = trialEval.energy;
                bestLineSearchInfo = trialEval.info;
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
            if opts.verbose
                fprintf("outer=%4d  inner=%3d  step=rejected   ls=%s  E=% .12g  F=% .12g  |grad|=% .3e  eta=% .3e  trials=%d  eigSolves=%d  t=% .3fs\n", ...
                    outer, inner, char(lineSearchObjective), E, objective, lastGradNorm, ...
                    stepScale, trials, lineSearchEigenSolves, toc(iterTimer));
            end
            break;
        end

        stepNorm = norm(stepScale * directionVec);
        totalStep = totalStep + stepNorm;
        params = bestParams;
        objective = bestObjective;
        cache = bestCache;
        E = bestEnergy;
        coefficientsProfiledForCurrentQ = lineSearchObjective == "profiledc";

        if opts.verbose
            logdetS = gramLogdet(cache.S, opts.gramTolerance);
            fprintf("outer=%4d  inner=%3d  step=nonlinear  ls=%s  E=% .12g  F=% .12g  logdetS=% .6e  |grad|=% .3e  |dq|=% .3e  eta=% .3e  trials=%d  eigSolves=%d  t=% .3fs\n", ...
                outer, inner, char(lineSearchObjective), E, objective, logdetS, lastGradNorm, ...
                stepNorm, stepScale, trials, bestLineSearchInfo.eigSolves, toc(iterTimer));
            if lineSearchObjective == "profiledc"
                fprintf("             fixedC_trial_E=% .12g  profiled_trial_E=% .12g  minEigS=% .3e\n", ...
                    bestLineSearchInfo.fixedEnergy, bestLineSearchInfo.profiledEnergy, ...
                    bestLineSearchInfo.minGramEigenvalue);
            end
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
        lineSearchEigenSolveHist(outer) = lineSearchEigenSolves;
        amplitudeSolveCountHist(outer) = 0;
        break;
    end

    if lineSearchObjective == "profiledc"
        ampEnergyHist(outer) = E;
        energyHist(outer) = E;
        objectiveHist(outer) = objective;
        stepNormHist(outer) = totalStep;
        gradNormHist(outer) = lastGradNorm;
        iterTimeHist(outer) = toc(iterTimer);
        lineSearchEigenSolveHist(outer) = lineSearchEigenSolves;
        amplitudeSolveCountHist(outer) = 0;

        if hotStopRequested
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
        continue;
    end

    if coefficientsProfiledForCurrentQ
        ampEnergy = E;
        amplitudeSolveCount = 0;
    else
        [Hmat, S, cache] = gcs.superpositionMatrices(params, H, struct("Cache", cache));
        [cNew, ampEnergy] = gcs.solveSuperpositionAmplitudes(Hmat, S, struct( ...
            "GramTolerance", opts.gramTolerance));
        params.c = cNew;
        [E, cache] = gcs.superpositionEnergy(params, H);
        amplitudeSolveCount = 1;
    end
    logdetS = gramLogdet(cache.S, opts.gramTolerance);
    linearObjective = E - currentBarrierKappa * logdetS;

    ampEnergyHist(outer) = ampEnergy;
    energyHist(outer) = E;
    objectiveHist(outer) = linearObjective;
    stepNormHist(outer) = totalStep;
    gradNormHist(outer) = lastGradNorm;
    iterTimeHist(outer) = toc(iterTimer);
    lineSearchEigenSolveHist(outer) = lineSearchEigenSolves;
    amplitudeSolveCountHist(outer) = amplitudeSolveCount;

    if opts.verbose
        fprintf("outer=%4d  inner=%3d  step=linear     ls=%s  E=% .12g  F=% .12g  logdetS=% .6e  Eamp=% .12g  |dq_total|=% .3e  ampSolves=%d  eigSolves=%d  t=% .3fs\n", ...
            outer, 0, char(lineSearchObjective), E, linearObjective, logdetS, ampEnergy, ...
            totalStep, amplitudeSolveCount, lineSearchEigenSolves, iterTimeHist(outer));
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
    lineSearchEigenSolveHist(used), ...
    amplitudeSolveCountHist(used), ...
    'VariableNames', {'outer', 'energy', 'objective', 'amplitudeEnergy', ...
    'gradNorm', 'stepNorm', 'iterTime', 'lineSearchEigenSolves', ...
    'amplitudeSolveCount'});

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
opts.metricSolveMethod = "regularized";
opts.lineSearchObjective = "fixedC";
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
end

function mode = normalizeLineSearchObjective(value)
mode = lower(string(value));
if mode ~= "fixedc" && mode ~= "profiledc"
    error("gcs:optimizeSuperposition:UnknownLineSearchObjective", ...
        "lineSearchObjective must be 'fixedC' or 'profiledC'.");
end
end

function eval = evaluateLineSearchObjective(params, H, cache, mode, barrierKappa, gramTolerance)
eval = struct();
eval.ok = false;
eval.params = params;
eval.cache = cache;
eval.objective = inf;
eval.energy = inf;
eval.info = struct("fixedEnergy", NaN, "profiledEnergy", NaN, ...
    "eigSolves", 0, "minGramEigenvalue", NaN, "gramIsPD", false, ...
    "cholFlag", NaN, "logdetS", NaN, "error", []);

switch mode
    case "fixedc"
        % Fixed-c line search: evaluate E(q_trial,c_current), plus the
        % optional log-det barrier exactly as in the original implementation.
        [F, E, trialCache, info] = gcs.superpositionObjective(params, H, struct( ...
            "BarrierKappa", barrierKappa, ...
            "GramTolerance", gramTolerance, ...
            "Cache", cache));
        gramOk = isGramPositive(trialCache.S, gramTolerance) && info.gramIsPD;
        eval.ok = gramOk;
        eval.params = params;
        eval.cache = trialCache;
        eval.objective = F;
        eval.energy = E;
        eval.info.fixedEnergy = E;
        eval.info.profiledEnergy = NaN;
        eval.info.eigSolves = 0;
        eval.info.gramIsPD = gramOk;
        eval.info.cholFlag = info.cholFlag;
        eval.info.logdetS = info.logdetS;

    case "profiledc"
        % Profiled-c line search: evaluate E_*(q_trial)=min_c E(q_trial,c)
        % by solving the same Rayleigh-Ritz generalized eigenproblem used by
        % the alternating amplitude update.
        try
            [Hmat, S, trialCache] = gcs.superpositionMatrices(params, H, struct("Cache", cache));
            fixedEnergy = fixedCoefficientEnergy(params.c, Hmat, S);
            [cTrial, Etrial, ampInfo] = gcs.solveSuperpositionAmplitudes(Hmat, S, struct( ...
                "GramTolerance", gramTolerance));
        catch err
            eval.info.eigSolves = 1;
            eval.info.error = err;
            if exist('trialCache', 'var') && isstruct(trialCache)
                eval.cache = trialCache;
            end
            if exist('S', 'var')
                eval.info.minGramEigenvalue = min(real(eig(full(0.5 * (S + S')))));
            end
            return;
        end

        logdetS = gramLogdet(S, gramTolerance);
        if barrierKappa ~= 0 && ~isfinite(logdetS)
            eval.info.eigSolves = 1;
            eval.info.minGramEigenvalue = ampInfo.minGramEigenvalue;
            eval.info.gramIsPD = false;
            eval.info.cholFlag = ampInfo.cholFlag;
            return;
        end

        profiledParams = params;
        profiledParams.c = cTrial;
        trialCache.params.c = cTrial;
        trialCache.HBranch = Hmat;
        trialCache.S = S;
        trialCache.energy = Etrial;
        trialCache.norm = real(cTrial' * S * cTrial);
        trialCache.rayleighNumerator = cTrial' * Hmat * cTrial;

        eval.ok = true;
        eval.params = profiledParams;
        eval.cache = trialCache;
        eval.objective = Etrial - barrierKappa * logdetS;
        eval.energy = Etrial;
        eval.info.fixedEnergy = fixedEnergy;
        eval.info.profiledEnergy = Etrial;
        eval.info.eigSolves = 1;
        eval.info.minGramEigenvalue = ampInfo.minGramEigenvalue;
        eval.info.gramIsPD = ampInfo.success;
        eval.info.cholFlag = ampInfo.cholFlag;
        eval.info.logdetS = logdetS;
end
end

function objective = profiledObjectiveValue(E, S, barrierKappa, gramTolerance)
if barrierKappa == 0
    objective = E;
else
    logdetS = gramLogdet(S, gramTolerance);
    objective = E - barrierKappa * logdetS;
end
end

function E = fixedCoefficientEnergy(c, Hmat, S)
c = c(:);
normVal = real(c' * S * c);
if normVal <= 0 || ~isfinite(normVal)
    E = NaN;
else
    E = real(c' * Hmat * c) / normVal;
end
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
