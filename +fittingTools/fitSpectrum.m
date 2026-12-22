function result = fitSpectrum(signal, basis, ppmRange, options)

arguments
    signal
    basis
    ppmRange

    % Automatic initialization
    options.peakNames string = strings(0,1)
    options.peakRanges (:,2) double = zeros(0,2)

    % Manual initialization
    options.initialShiftHz (1,1) double = NaN
    options.initialPhase (1,1) double = NaN

    % Optimization settings
    options.shiftToleranceHz (1,1) double ...
        {mustBePositive} = 3
end

%% Prepare fitting inputs

metaboliteNames = basis.metNames;
M = basis.numMetabs;

basisFids = basis.getBasisMatrix("time");

t = signal.timeAxis;
ppm = signal.ppmAxis;

mask = ppm >= ppmRange(1) & ...
    ppm <= ppmRange(2);

sFit = signal.spectrum(mask);
ppmFit = ppm(mask);

%% Estimate initial parameters

useAutomaticInit = ~isempty(options.peakNames) || ...
    ~isempty(options.peakRanges);

if useAutomaticInit

    assert(~isempty(options.peakNames) && ...
        ~isempty(options.peakRanges), ...
        'Both peak names and peak ranges must be provided.');

    assert(isnan(options.initialShiftHz) && ...
        isnan(options.initialPhase), ...
        'Do not combine automatic and manual initialization.');

    [shiftInitial, initialPhase, peakTable] = ...
        fittingTools.estimateInitialParameters( ...
        signal, basis, ...
        options.peakNames, ...
        options.peakRanges);

    initializationMode = "automatic";

else

    assert(isfinite(options.initialShiftHz) && ...
        isfinite(options.initialPhase), ...
        'Provide reference peaks or manual initial parameters.');

    shiftInitial = options.initialShiftHz;
    initialPhase = options.initialPhase;

    peakTable = table();

    initializationMode = "manual";

end

%% Optimization settings

maxCyclesB = 15;
cycleToleranceB = 1e-4;

alternateHistory = struct([]);

 % Nonlinear parameter initialization

    % theta = [gamma(1:M); delta(1:M); g; phi]
    %
    % gamma: Lorentzian FWHM in Hz
    % delta: metabolite shifts in Hz
    % g:     Gaussian FWHM in Hz
    % phi:   global phase in radians

    gammaInitial = 10;
    gamma0 = gammaInitial * ones(M, 1);
    gammaUpper = 10 * ones(M, 1);
    gammaLower = 0 * ones(M, 1);
    gammaScale = abs(gammaUpper - gammaLower);

    shiftTolerance = options.shiftToleranceHz;
    
    delta0 = shiftInitial * ones(M, 1);
    
    shiftUpper = (shiftInitial + shiftTolerance) * ones(M, 1);
    shiftLower = (shiftInitial - shiftTolerance) * ones(M, 1);
    shiftScale = abs(shiftUpper - shiftLower);

    globalBroad0 = 0;
    globalBroadUpper = 25;
    globalBroadLower = 0;
    globalBroadScale = abs(globalBroadUpper - globalBroadLower);

    phi0 = atan2(sin(initialPhase), ...
                 cos(initialPhase));
    phiUpper = pi;
    phiLower = -pi;
    phiScale = abs(phiUpper - phiLower);

    thetaInitial = [gamma0; delta0; globalBroad0; phi0];

    % Bounds in physical units
    lb = [gammaLower;
        shiftLower;
        globalBroadLower;
        phiLower];

    ub = [gammaUpper;
        shiftUpper;
        globalBroadUpper;
        phiUpper];

    % Parameter scaling for nonlinear optimization
    thetaScale = [gammaScale;
        shiftScale;
        globalBroadScale;
        phiScale];
    
    % Scale all 38 nonlinear parameters
    scaleB = thetaScale(:);
    xLB = lb(:) ./ scaleB;
    xUB = ub(:) ./ scaleB;

    optionsB = optimoptions("lsqnonlin", ...
    "Algorithm", "trust-region-reflective", ...
    "Display", "iter", ...
    "FiniteDifferenceType", "forward", ...
    "FiniteDifferenceStepSize", 1e-4, ...
    "TypicalX", ones(numel(thetaInitial),1), ...
    "MaxIterations", 150, ...
    "MaxFunctionEvaluations", 10000, ...
    "FunctionTolerance", 1e-8, ...
    "StepTolerance", 1e-8, ...
    "OptimalityTolerance", 1e-6);

    for cycle = 1:maxCyclesB
    
        fprintf("\n======= ALTERNATING CYCLE %d =======\n", cycle);
    
        % Step 1 - Optimize linear coefficients
    
        [rBefore, cFixed, ~, betaFixed] = ...
            fittingTools.profiledResidual(thetaInitial, basisFids, t, mask, sFit);
    
        errorBefore = norm(rBefore);
    
        % Step 2 - Optimize nonlinear parameters
        % cFixed and betaFixed stay constant throughout this step.
    
        objectiveFixed = @(x) fittingTools.profiledResidual( ...
            x(:) .* scaleB, ...
            basisFids, t, mask, sFit, cFixed, betaFixed);
    
        x0 = thetaInitial ./ scaleB;
    
        [xHat, ~, ~, exitflag, solverOutput] = ...
            lsqnonlin(objectiveFixed, x0, xLB, xUB, optionsB);
    
        thetaCandidate = xHat(:) .* scaleB;
    
        % Step 3 - Re-estimate linear coefficients
    
        [rCandidate, ~, ~, ~] = ...
            fittingTools.profiledResidual(thetaCandidate, ...
                             basisFids, t, mask, sFit);
    
        candidateError = norm(rCandidate);
    
        % Only accept improvements to the full profiled objective
        accepted = candidateError < errorBefore;
    
        if accepted
            thetaInitial = thetaCandidate;
            errorAfter = candidateError;
        else
            errorAfter = errorBefore;
        end
    
        improvement = errorBefore - errorAfter;
    
        % Record results
    
        alternateHistory(cycle).cycle = cycle;
        alternateHistory(cycle).theta = thetaInitial;
        alternateHistory(cycle).relativeResidual = errorAfter;
        alternateHistory(cycle).improvement = improvement;
        alternateHistory(cycle).accepted = accepted;
        alternateHistory(cycle).exitflag = exitflag;
        alternateHistory(cycle).solverOutput = solverOutput;
    
        fprintf("Before: %.4f%%\n", 100*errorBefore);
        fprintf("After:  %.4f%%\n", 100*errorAfter);
        fprintf("Improvement: %.4f percentage points\n", ...
            100*improvement);
    
        if improvement < cycleToleranceB
            fprintf("Stopping: improvement below tolerance.\n");
            break;
        end
    end

    %% Final fit

    [r, cHat, sHat, betaHat, baselineHat] = ...
        fittingTools.profiledResidual( ...
        thetaInitial, basisFids, t, mask, sFit);

    %% Store results

    result = struct();

    result.metaboliteNames = metaboliteNames;
    result.theta = thetaInitial;
    result.concentrations = cHat;
    result.beta = betaHat;
    result.baseline = baselineHat;
    result.lowerBounds = lb;
    result.upperBounds = ub;

    result.measured = sFit;
    result.fitted = sHat;
    result.residual = sFit - sHat;
    result.relativeError = norm(r);

    result.ppm = ppmFit;
    result.mask = mask;
    result.history = alternateHistory;

    result.initialization.mode = initializationMode;
    result.initialization.shiftHz = shiftInitial;
    result.initialization.phaseRad = phi0;
    result.initialization.peakTable = peakTable;
    
end

