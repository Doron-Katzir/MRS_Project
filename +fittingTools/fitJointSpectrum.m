function result = fitJointSpectrum( ...
    sigOFF, basisOFF, sigON, basisON, ...
    resultOFF, resultON)

    metaboliteNames = resultOFF.metaboliteNames;
    M = numel(metaboliteNames);
    P = 2*M + 2;

    % Validate compatibility
    assert(isequal(resultOFF.metaboliteNames, ...
                   resultON.metaboliteNames));

    assert(isequal(resultOFF.mask, resultON.mask));
    assert(isequal(sigOFF.timeAxis, sigON.timeAxis));

    % Extract data
    basisFidsOFF = basisOFF.getBasisMatrix("time");
    basisFidsON = basisON.getBasisMatrix("time");

    t = sigOFF.timeAxis;
    mask = resultOFF.mask;

    sOFF = resultOFF.measured(:);
    sON = resultON.measured(:);

    % Initialize from independent fits
    theta = [resultOFF.theta(:); resultON.theta(:)];

    % Single-spectrum parameter bounds
    lbSingle = [ ...
        zeros(M,1); ...
        -1.054 * ones(M,1); ...
        0; ...
        -pi];

    ubSingle = [ ...
        10 * ones(M,1); ...
        4.946 * ones(M,1); ...
        25; ...
        pi];

    % Joint parameter bounds
    lb = [lbSingle; lbSingle];
    ub = [ubSingle; ubSingle];

    % Parameter scaling
    scale = ub - lb;

    xLB = lb ./ scale;
    xUB = ub ./ scale;

    % Optimization settings
    maxCycles = 15;
    cycleTolerance = 1e-4;

    options = optimoptions("lsqnonlin", ...
        "Algorithm", "trust-region-reflective", ...
        "Display", "iter", ...
        "FiniteDifferenceType", "forward", ...
        "FiniteDifferenceStepSize", 1e-4, ...
        "TypicalX", ones(numel(theta),1), ...
        "MaxIterations", 150, ...
        "MaxFunctionEvaluations", 10000, ...
        "FunctionTolerance", 1e-8, ...
        "StepTolerance", 1e-8, ...
        "OptimalityTolerance", 1e-6);

    history = struct([]);

    for cycle = 1:maxCycles

        fprintf('\n======= JOINT CYCLE %d =======\n', cycle);

        % Step 1: Linear optimization
        [rBefore, cFixed, ~, betaFixed] = ...
            fittingTools.profiledResidualJoint( ...
                theta, basisFidsOFF, basisFidsON, ...
                t, mask, sOFF, sON);

        errorBefore = norm(rBefore);

        % Step 2: Nonlinear optimization
        objectiveFixed = @(x) ...
            fittingTools.profiledResidualJoint( ...
                x(:) .* scale, ...
                basisFidsOFF, basisFidsON, ...
                t, mask, sOFF, sON, ...
                cFixed, betaFixed);

        [xOpt, ~, ~, exitflag, solverOutput] = ...
            lsqnonlin(objectiveFixed, ...
                theta ./ scale, xLB, xUB, options);

        thetaCandidate = xOpt(:) .* scale;

        % Step 3: Re-optimize linear coefficients
        rAfter = fittingTools.profiledResidualJoint( ...
            thetaCandidate, ...
            basisFidsOFF, basisFidsON, ...
            t, mask, sOFF, sON);

        errorAfter = norm(rAfter);
        improvement = errorBefore - errorAfter;

        accepted = errorAfter <= errorBefore;

        if accepted
            theta = thetaCandidate;
        end

        % Store optimization history
        history(cycle).cycle = cycle;
        history(cycle).theta = theta;
        history(cycle).relativeResidual = ...
            min(errorBefore, errorAfter);
        history(cycle).improvement = improvement;
        history(cycle).accepted = accepted;
        history(cycle).exitflag = exitflag;
        history(cycle).solverOutput = solverOutput;

        fprintf('Before: %.4f%%\n', 100*errorBefore);
        fprintf('After: %.4f%%\n', 100*errorAfter);
        fprintf('Improvement: %.4f percentage points\n', ...
            100*improvement);

        if ~accepted || improvement < cycleTolerance
            break;
        end

    end

    % Final joint fit
    [r, cHat, sHat, betaHat, baselineHat] = ...
        fittingTools.profiledResidualJoint( ...
            theta, basisFidsOFF, basisFidsON, ...
            t, mask, sOFF, sON);

    % Separate fitted spectra
    K = numel(sOFF);

    fittedOFF = sHat(1:K);
    fittedON = sHat(K+1:end);

    residualOFF = sOFF - fittedOFF;
    residualON = sON - fittedON;

    % Joint results
    result.metaboliteNames = metaboliteNames;
    result.theta = theta;
    result.concentrations = cHat;
    result.beta = betaHat;
    result.measured = [sOFF; sON];
    result.fitted = sHat;
    result.baseline = baselineHat;
    result.residual = [residualOFF; residualON];
    result.relativeError = norm(r);
    result.mask = mask;
    result.history = history;

    % Individual OFF results from joint fit
    result.OFF = resultOFF;
    result.OFF.theta = theta(1:P);
    result.OFF.concentrations = cHat;
    result.OFF.beta = betaHat(1:4);
    result.OFF.fitted = fittedOFF;
    result.OFF.baseline = baselineHat(1:K);
    result.OFF.residual = residualOFF;
    result.OFF.relativeError = ...
        norm(residualOFF) / norm(sOFF);
    result.OFF.history = [];

    % Individual ON results from joint fit
    result.ON = resultON;
    result.ON.theta = theta(P+1:end);
    result.ON.concentrations = cHat;
    result.ON.beta = betaHat(5:8);
    result.ON.fitted = fittedON;
    result.ON.baseline = baselineHat(K+1:end);
    result.ON.residual = residualON;
    result.ON.relativeError = ...
        norm(residualON) / norm(sON);
    result.ON.history = [];

end