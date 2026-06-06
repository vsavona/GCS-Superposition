function out = spinJastrowVMC(H, opts)
%SPINJASTROWVMC Variational Monte Carlo with spin-Jastrow ansatz.
%
%   out = spinJastrowVMC(H, opts)
%
%   The ansatz is
%
%       log psi(sigma) = sum_i a_i sigma_i
%                      + sum_{i<j} J_ij sigma_i sigma_j,
%
%   where sigma_i = +/- 1.
%
%   H is the Hamiltonian struct produced by makeHamiltonian.
%
%   opts fields:
%       MaxIter              default 100
%       NumSamples           default 2000
%       BurnInSweeps         default 200
%       SweepsBetweenSamples default 1
%       StepSize             default 0.05
%       StepDecay            default 1.0
%       DiagShift            default 1e-3
%       InitialScale         default 1e-3
%       ComplexParameters    default true
%       DenseQGTMaxParams    default 1500
%       UseDenseQGT          default "auto"  % true, false, or "auto"
%       PCGTol               default 1e-6
%       PCGMaxIter           default 300
%       MaxUpdateNorm        default Inf
%       Verbose              default true
%       PrintEvery           default 1
%       Seed                 default []
%       InitialTheta         optional
%       InitialA             optional
%       InitialJ             optional
%
%   Output:
%       out.energy
%       out.theta
%       out.a
%       out.J
%       out.history
%       out.qgtLast          dense QGT from the last iteration, if built
%
%   Pauli convention:
%       op = 1 : sigma_x
%       op = 2 : sigma_y
%       op = 3 : sigma_z
%
%   The computational basis is the sigma_z basis.

    if nargin < 2
        opts = struct();
    end
    opts = setDefaultOpts(opts);

    if ~isempty(opts.Seed)
        rng(opts.Seed);
    end

    N = H.N;

    [pairI, pairJ] = find(triu(true(N), 1));
    pairI = pairI(:);
    pairJ = pairJ(:);
    numPairs = numel(pairI);
    numParams = N + numPairs;

    Hfast = precomputeHamiltonianTerms(H);

    theta = initializeTheta(opts, N, pairI, pairJ, numParams);

    history.energy = zeros(opts.MaxIter, 1);
    history.energyImag = zeros(opts.MaxIter, 1);
    history.energyVariance = zeros(opts.MaxIter, 1);
    history.gradNorm = zeros(opts.MaxIter, 1);
    history.updateNorm = zeros(opts.MaxIter, 1);
    history.acceptance = zeros(opts.MaxIter, 1);
    history.stepSize = zeros(opts.MaxIter, 1);
    history.pcgFlag = nan(opts.MaxIter, 1);
    history.pcgRelres = nan(opts.MaxIter, 1);

    qgtLast = [];

    for it = 1:opts.MaxIter

        stepThis = opts.StepSize * opts.StepDecay^(it - 1);

        buildDenseQGT = decideDenseQGT(opts, numParams);

        stats = estimateMCMCStats( ...
            Hfast, theta, N, pairI, pairJ, opts, buildDenseQGT);

        E = stats.energy;
        g = stats.gradient;

        if opts.ComplexParameters
            rhs = -g;
        else
            rhs = -2 * real(g);
        end

        if buildDenseQGT
            S = stats.qgt;

            if ~opts.ComplexParameters
                S = real(S);
            end

            A = S + opts.DiagShift * eye(numParams);
            dtheta = A \ rhs;

            qgtLast = S;
            pcgFlag = NaN;
            pcgRelres = NaN;
        else
            D = stats.centeredOperators;
            ns = size(D, 1);

            if opts.ComplexParameters
                Afun = @(x) (D' * (D * x)) / ns + opts.DiagShift * x;
            else
                Dreal = real(D);
                Afun = @(x) (Dreal' * (Dreal * x)) / ns + opts.DiagShift * x;
            end

            [dtheta, pcgFlag, pcgRelres] = pcg( ...
                Afun, rhs, opts.PCGTol, opts.PCGMaxIter);

            qgtLast = [];
        end

        updNorm = norm(dtheta);
        if updNorm > opts.MaxUpdateNorm
            dtheta = dtheta * (opts.MaxUpdateNorm / updNorm);
            updNorm = opts.MaxUpdateNorm;
        end

        theta = theta + stepThis * dtheta;

        if ~opts.ComplexParameters
            theta = real(theta);
        end

        history.energy(it) = real(E);
        history.energyImag(it) = imag(E);
        history.energyVariance(it) = stats.energyVariance;
        history.gradNorm(it) = norm(g);
        history.updateNorm(it) = updNorm;
        history.acceptance(it) = stats.acceptance;
        history.stepSize(it) = stepThis;
        history.pcgFlag(it) = pcgFlag;
        history.pcgRelres(it) = pcgRelres;

        if opts.Verbose && (it == 1 || mod(it, opts.PrintEvery) == 0)
            fprintf(['it %4d | E = %+ .12e | Im(E) = %+ .2e | ', ...
                     'Var(E) = %.3e | |g| = %.3e | acc = %.2f\n'], ...
                     it, real(E), imag(E), stats.energyVariance, ...
                     norm(g), stats.acceptance);
        end
    end

    [a, J] = unpackTheta(theta, N, pairI, pairJ);

    out = struct();
    out.energy = history.energy(end);
    out.theta = theta;
    out.a = a;
    out.J = J;
    out.history = history;
    out.qgtLast = qgtLast;
    out.pairI = pairI;
    out.pairJ = pairJ;
    out.options = opts;
end

% -------------------------------------------------------------------------
% Options
% -------------------------------------------------------------------------

function opts = setDefaultOpts(opts)

    opts = setIfMissing(opts, "MaxIter", 100);
    opts = setIfMissing(opts, "NumSamples", 2000);
    opts = setIfMissing(opts, "BurnInSweeps", 200);
    opts = setIfMissing(opts, "SweepsBetweenSamples", 1);

    opts = setIfMissing(opts, "StepSize", 0.05);
    opts = setIfMissing(opts, "StepDecay", 1.0);
    opts = setIfMissing(opts, "DiagShift", 1e-3);
    opts = setIfMissing(opts, "MaxUpdateNorm", Inf);

    opts = setIfMissing(opts, "InitialScale", 1e-3);
    opts = setIfMissing(opts, "ComplexParameters", true);

    opts = setIfMissing(opts, "UseDenseQGT", "auto");
    opts = setIfMissing(opts, "DenseQGTMaxParams", 1500);
    opts = setIfMissing(opts, "PCGTol", 1e-6);
    opts = setIfMissing(opts, "PCGMaxIter", 300);

    opts = setIfMissing(opts, "Verbose", true);
    opts = setIfMissing(opts, "PrintEvery", 1);
    opts = setIfMissing(opts, "Seed", []);

    opts = setIfMissing(opts, "InitialTheta", []);
    opts = setIfMissing(opts, "InitialA", []);
    opts = setIfMissing(opts, "InitialJ", []);

    opts = setIfMissing(opts, "PairMoveProbJ1", 0.45);
    opts = setIfMissing(opts, "PairMoveProbJ2", 0.45);
    opts = setIfMissing(opts, "PairMoveProbRandom", 0.10);
    pTot = opts.PairMoveProbJ1 + opts.PairMoveProbJ2 + opts.PairMoveProbRandom;
    opts.PairMoveProbJ1 = opts.PairMoveProbJ1 / pTot;
    opts.PairMoveProbJ2 = opts.PairMoveProbJ2 / pTot;
    opts.PairMoveProbRandom = opts.PairMoveProbRandom / pTot;
end

function opts = setIfMissing(opts, name, value)
    if ~isfield(opts, name)
        opts.(name) = value;
    end
end

function tf = decideDenseQGT(opts, numParams)
    mode = opts.UseDenseQGT;

    if islogical(mode)
        tf = mode;
        return;
    end

    if isstring(mode) || ischar(mode)
        mode = char(mode);
        switch lower(mode)
            case "auto"
                tf = numParams <= opts.DenseQGTMaxParams;
            case {"true", "yes", "dense"}
                tf = true;
            case {"false", "no", "pcg", "matrixfree"}
                tf = false;
            otherwise
                error("Unknown UseDenseQGT option.");
        end
    else
        error("UseDenseQGT must be true, false, or ""auto"".");
    end
end

% -------------------------------------------------------------------------
% Initialization and parameter packing
% -------------------------------------------------------------------------

function theta = initializeTheta(opts, N, pairI, pairJ, numParams)

    if ~isempty(opts.InitialTheta)
        theta = opts.InitialTheta(:);
        if numel(theta) ~= numParams
            error("InitialTheta has wrong length.");
        end
        return;
    end

    if opts.ComplexParameters
        theta = opts.InitialScale * ...
            (randn(numParams, 1) + 1i * randn(numParams, 1)) ...
            / sqrt(max(N, 1));
    else
        theta = opts.InitialScale * randn(numParams, 1) / sqrt(max(N, 1));
    end

    if ~isempty(opts.InitialA)
        a0 = opts.InitialA(:);
        if numel(a0) ~= N
            error("InitialA must have length H.N.");
        end
        theta(1:N) = a0;
    end

    if ~isempty(opts.InitialJ)
        J0 = opts.InitialJ;
        if ~isequal(size(J0), [N, N])
            error("InitialJ must be an N-by-N matrix.");
        end
        idx = sub2ind([N, N], pairI, pairJ);
        theta(N+1:end) = J0(idx);
    end

    if ~opts.ComplexParameters
        theta = real(theta);
    end
end

function [a, J] = unpackTheta(theta, N, pairI, pairJ)

    a = theta(1:N);

    J = zeros(N, N);
    idxUpper = sub2ind([N, N], pairI, pairJ);
    idxLower = sub2ind([N, N], pairJ, pairI);

    J(idxUpper) = theta(N+1:end);
    J(idxLower) = theta(N+1:end);

    J(1:N+1:end) = 0;
end

% -------------------------------------------------------------------------
% Hamiltonian preprocessing
% -------------------------------------------------------------------------

function Hf = precomputeHamiltonianTerms(H)

    Hf = struct();

    if isfield(H, "oneBody")
        one = H.oneBody;
    else
        one = struct("site", [], "op", uint8([]), "coeff", complex([]));
    end

    if isfield(H, "twoBody")
        two = H.twoBody;
    elseif isfield(H, "couplings")
        two = H.couplings;
    else
        two = struct("site1", [], "site2", [], ...
                     "op1", uint8([]), "op2", uint8([]), ...
                     "coeff", complex([]));
    end

    oneSite = double(one.site(:));
    oneOp = uint8(one.op(:));
    oneCoeff = complex(one.coeff(:));

    maskX = oneOp == 1;
    maskY = oneOp == 2;
    maskZ = oneOp == 3;

    Hf.oneX.site = oneSite(maskX);
    Hf.oneX.coeff = oneCoeff(maskX);

    Hf.oneY.site = oneSite(maskY);
    Hf.oneY.coeff = oneCoeff(maskY);

    Hf.oneZ.site = oneSite(maskZ);
    Hf.oneZ.coeff = oneCoeff(maskZ);

    site1 = double(two.site1(:));
    site2 = double(two.site2(:));
    op1 = uint8(two.op1(:));
    op2 = uint8(two.op2(:));
    coeff = complex(two.coeff(:));

    maskXX = op1 == 1 & op2 == 1;
    maskYY = op1 == 2 & op2 == 2;
    maskZZ = op1 == 3 & op2 == 3;

    handled = maskXX | maskYY | maskZZ;
    maskOther = ~handled;

    Hf.twoXX.i = site1(maskXX);
    Hf.twoXX.j = site2(maskXX);
    Hf.twoXX.coeff = coeff(maskXX);

    Hf.twoYY.i = site1(maskYY);
    Hf.twoYY.j = site2(maskYY);
    Hf.twoYY.coeff = coeff(maskYY);

    Hf.twoZZ.i = site1(maskZZ);
    Hf.twoZZ.j = site2(maskZZ);
    Hf.twoZZ.coeff = coeff(maskZZ);

    % Generic fallback for mixed Pauli products, not produced by the
    % makeHamiltonian function in the question, but useful for robustness.
    Hf.twoOther.i = site1(maskOther);
    Hf.twoOther.j = site2(maskOther);
    Hf.twoOther.op1 = op1(maskOther);
    Hf.twoOther.op2 = op2(maskOther);
    Hf.twoOther.coeff = coeff(maskOther);
end

% -------------------------------------------------------------------------
% Monte Carlo estimation
% -------------------------------------------------------------------------

function stats = estimateMCMCStats(Hf, theta, N, pairI, pairJ, opts, buildDenseQGT)

    [a, J] = unpackTheta(theta, N, pairI, pairJ);

    numPairs = numel(pairI);
    numParams = N + numPairs;
    ns = opts.NumSamples;

    s = initialZeroMagnetizationSpinConfig(N);
    b = a + J * s;

    % Burn-in.
    numBurnSteps = opts.BurnInSweeps * N;
    for t = 1:numBurnSteps
        % [s, b] = proposePairSpinFlip(s, b, J);
        [s, b, acc] = proposeJ1J2PairMove(s, b, J, opts.bondsJ1, opts.bondsJ2, opts);
    end

    O = zeros(ns, numParams);
    Eloc = complex(zeros(ns, 1));

    accepted = 0;
    proposed = 0;

    numStepsBetween = opts.SweepsBetweenSamples * N;

    for sample = 1:ns

        for t = 1:numStepsBetween
            proposed = proposed + 1;
            % [s, b, acc] = proposePairSpinFlip(s, b, J);
            [s, b, acc] = proposeJ1J2PairMove(s, b, J, opts.bondsJ1, opts.bondsJ2, opts);
            accepted = accepted + acc;
        end

        O(sample, 1:N) = s.';
        O(sample, N+1:end) = (s(pairI) .* s(pairJ)).';

        Eloc(sample) = localEnergy(Hf, s, a, J, b);
    end

    Omean = mean(O, 1);
    D = O - Omean;

    Emean = mean(Eloc);
    Ecentered = Eloc - Emean;

    grad = (D' * Ecentered) / ns;

    stats = struct();
    stats.energy = Emean;
    stats.energyVariance = real(mean(abs(Ecentered).^2));
    stats.gradient = grad;

    if proposed > 0
        stats.acceptance = accepted / proposed;
    else
        stats.acceptance = NaN;
    end

    if buildDenseQGT
        S = (D' * D) / ns;
        S = 0.5 * (S + S');
        stats.qgt = S;
        stats.centeredOperators = [];
    else
        stats.qgt = [];
        stats.centeredOperators = D;
    end
end

function [s, b, accepted] = proposeSingleSpinFlip(s, b, J)

    N = numel(s);
    i = randi(N);

    sOld = s(i);

    deltaLogPsi = -2 * sOld * b(i);
    logAcceptRatio = 2 * real(deltaLogPsi);

    if log(rand) < min(0, logAcceptRatio)
        s(i) = -sOld;
        b = b - 2 * sOld * J(:, i);
        accepted = 1;
    else
        accepted = 0;
    end
end

% -------------------------------------------------------------------------
% Local energy
% -------------------------------------------------------------------------

function E = localEnergy(Hf, s, a, J, b)

    %#ok<INUSD>
    % a is not explicitly needed here because b = a + J*s already contains
    % the local Jastrow field.

    E = complex(0.0);

    % One-body sigma_z terms.
    if ~isempty(Hf.oneZ.site)
        i = Hf.oneZ.site;
        E = E + sum(Hf.oneZ.coeff .* s(i));
    end

    % One-body sigma_x terms.
    for n = 1:numel(Hf.oneX.site)
        i = Hf.oneX.site(n);
        ratio = exp(deltaOneFlip(i, s, b));
        E = E + Hf.oneX.coeff(n) * ratio;
    end

    % One-body sigma_y terms.
    % <s|sigma_y|s_flipped> = -i s_i
    for n = 1:numel(Hf.oneY.site)
        i = Hf.oneY.site(n);
        ratio = exp(deltaOneFlip(i, s, b));
        matEl = -1i * s(i);
        E = E + Hf.oneY.coeff(n) * matEl * ratio;
    end

    % Two-body sigma_z sigma_z terms.
    if ~isempty(Hf.twoZZ.i)
        i = Hf.twoZZ.i;
        j = Hf.twoZZ.j;
        E = E + sum(Hf.twoZZ.coeff .* s(i) .* s(j));
    end

    % Two-body sigma_x sigma_x terms.
    for n = 1:numel(Hf.twoXX.i)
        i = Hf.twoXX.i(n);
        j = Hf.twoXX.j(n);
        ratio = exp(deltaTwoFlips(i, j, s, J, b));
        E = E + Hf.twoXX.coeff(n) * ratio;
    end

    % Two-body sigma_y sigma_y terms.
    % <s|sigma_y_i sigma_y_j|s_flipped_i_flipped_j>
    %     = (-i s_i)(-i s_j) = -s_i s_j
    for n = 1:numel(Hf.twoYY.i)
        i = Hf.twoYY.i(n);
        j = Hf.twoYY.j(n);
        ratio = exp(deltaTwoFlips(i, j, s, J, b));
        matEl = -s(i) * s(j);
        E = E + Hf.twoYY.coeff(n) * matEl * ratio;
    end

    % Generic fallback for mixed Pauli products.
    for n = 1:numel(Hf.twoOther.i)
        i = Hf.twoOther.i(n);
        j = Hf.twoOther.j(n);
        op1 = Hf.twoOther.op1(n);
        op2 = Hf.twoOther.op2(n);

        flipI = op1 == 1 || op1 == 2;
        flipJ = op2 == 1 || op2 == 2;

        if flipI && flipJ
            delta = deltaTwoFlips(i, j, s, J, b);
        elseif flipI
            delta = deltaOneFlip(i, s, b);
        elseif flipJ
            delta = deltaOneFlip(j, s, b);
        else
            delta = 0;
        end

        matEl = pauliMatrixElementRowCurrent(op1, s(i)) ...
              * pauliMatrixElementRowCurrent(op2, s(j));

        E = E + Hf.twoOther.coeff(n) * matEl * exp(delta);
    end
end

function d = deltaOneFlip(i, s, b)
    d = -2 * s(i) * b(i);
end

function d = deltaTwoFlips(i, j, s, J, b)
    d = -2 * (s(i) * b(i) + s(j) * b(j)) ...
        + 4 * J(i, j) * s(i) * s(j);
end

function m = pauliMatrixElementRowCurrent(op, si)
    switch op
        case 1
            % sigma_x flips spin, matrix element 1.
            m = 1;
        case 2
            % <s|sigma_y|flipped s> = -i s.
            m = -1i * si;
        case 3
            % sigma_z is diagonal.
            m = si;
        otherwise
            error("Unknown Pauli operator index.");
    end
end

function s = initialZeroMagnetizationSpinConfig(N)

    if mod(N, 2) ~= 0
        error("Zero magnetization requires an even number of spins.");
    end

    s = [-ones(N/2,1); ones(N/2,1)];
    s = s(randperm(N));
end

function [s, b, accepted] = proposePairSpinFlip(s, b, J)

    upSites = find(s == 1);
    downSites = find(s == -1);

    i = upSites(randi(numel(upSites)));
    j = downSites(randi(numel(downSites)));

    si = s(i);
    sj = s(j);

    % Both spins are flipped.
    deltaLogPsi = -2 * si * b(i) ...
                  -2 * sj * b(j) ...
                  +4 * J(i,j) * si * sj;

    logAcceptRatio = 2 * real(deltaLogPsi);

    if log(rand) < min(0, logAcceptRatio)

        s(i) = -si;
        s(j) = -sj;

        % Update b = a + J*s after flipping i and j.
        b = b - 2 * si * J(:, i) ...
              - 2 * sj * J(:, j);

        accepted = 1;
    else
        accepted = 0;
    end
end

function [s, b, accepted] = proposeJ1J2PairMove(s, b, Jvar, bondsJ1, bondsJ2, opts)

    r = rand;

    pJ1 = opts.PairMoveProbJ1;
    pJ2 = opts.PairMoveProbJ2;

    if r < pJ1
        [i, j, valid] = chooseBondPair(s, bondsJ1);
    elseif r < pJ1 + pJ2
        [i, j, valid] = chooseBondPair(s, bondsJ2);
    else
        [i, j, valid] = chooseRandomOppositePair(s);
    end

    if ~valid
        accepted = 0;
        return;
    end

    si = s(i);
    sj = s(j);

    % Ratio psi(s') / psi(s) for flipping i and j.
    deltaLogPsi = -2 * si * b(i) ...
                  -2 * sj * b(j) ...
                  +4 * Jvar(i,j) * si * sj;

    logAcceptRatio = 2 * real(deltaLogPsi);

    if log(rand) < min(0, logAcceptRatio)

        s(i) = -si;
        s(j) = -sj;

        % Update b = a + Jvar*s.
        b = b - 2 * si * Jvar(:, i) ...
              - 2 * sj * Jvar(:, j);

        accepted = 1;
    else
        accepted = 0;
    end
end

function [i, j, valid] = chooseBondPair(s, bonds)

    nb = size(bonds, 1);
    e = randi(nb);

    i = bonds(e, 1);
    j = bonds(e, 2);

    valid = (s(i) ~= s(j));
end

function [i, j, valid] = chooseRandomOppositePair(s)

    upSites = find(s == 1);
    downSites = find(s == -1);

    if isempty(upSites) || isempty(downSites)
        i = 1;
        j = 1;
        valid = false;
        return;
    end

    i = upSites(randi(numel(upSites)));
    j = downSites(randi(numel(downSites)));

    valid = true;
end


