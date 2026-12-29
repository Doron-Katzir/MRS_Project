    clear;
    close all;
    clc;
    
    %% Configuration
    
    workingDir = "C:\Users\User\Documents\Thesis_Lab\MRS_Project\" + ...
        "MegaPRESS";
    
    filePath = fullfile(workingDir, "Data\MPDataExportCoils.mat");
    
    basisDir = fullfile(workingDir, "Basis_Measured");
    
    measurementIdx = 42;
    
    % Acquisition selection:
    % []    = all sets
    % 1:48  = first half
    % 49:96 = second half
    setIndices = [1: 48];
    
    referencePPM = 4.7;
    ppmRange = [1.5, 4.2];
    noiseRange = [8, 10];
    
    peakNamesOFF = ["NAA"; "PCr"; "GPC"];

    peakRangesOFF = [
        1.85, 2.15
        2.90, 3.12
        3.12, 3.35
        ];

    % Exclude suppressed NAA peak from ON initialization
    peakNamesON = peakNamesOFF(2:3);
    peakRangesON = peakRangesOFF(2:3,:);
    
    %% Load dataset
    
    dataset = dataTools.loadDataset(filePath);
    
    %% Extract measurement
    
    measurement = dataTools.extractMeasurement( ...
        dataset, measurementIdx, ...
        isMegaPRESS = true, ...
        referencePPM = referencePPM, ...
        createSignals = true, ...
        setIndices = setIndices);
    
    fprintf('Measurement %d: using %d out of %d sets.\n', ...
        measurementIdx, ...
        measurement.numSelectedSets, ...
        measurement.numSets);
    
    %% Access signals
    
    sigON = measurement.ON;
    sigOFF = measurement.OFF;
    
    sigDIFF = sigON - sigOFF;
    
    %% Validation
    
    assert(isequal(sigON.fid, measurement.fidON));
    assert(isequal(sigOFF.fid, measurement.fidOFF));
    
    disp('Signal construction passed.');
    
    
    %% Plot
    
    figure;
    hold on;
    
    hOFF  = sigOFF.plot();
    hON   = sigON.plot();
    hDIFF = sigDIFF.plot();
    
    xlim([0.5, 4.5]);
    
    legend([hOFF, hON, hDIFF], ...
        {'OFF', 'ON', 'DIFF'}, ...
        'Location', 'best', ...
        'Visible', 'on');
    
    title('MEGA-PRESS spectra');
    
    hold off;
    
    %% Load matched basis functions
    
    basisOFF = basisTools.loadBasis( ...
        fullfile(basisDir, "editOFF.basis"));
    
    basisON = basisTools.loadBasis( ...
        fullfile(basisDir, "editON.basis"));
    
    %% Compare acquisition parameters
    
    measured = sigOFF;
    simulated = basisOFF.signals(1);
    
    disp(table( ...
        ["B0"; "SW"; "dwellTime"; "numPts"; ...
         "TE"; "HzPerPPM"; "referencePPM"], ...
        [measured.B0; measured.SW; measured.dwellTime; ...
         measured.numPts; measured.TE; ...
         measured.HzPerPPM; measured.referencePPM], ...
        [simulated.B0; simulated.SW; simulated.dwellTime; ...
         simulated.numPts; simulated.TE; ...
         simulated.HzPerPPM; simulated.referencePPM], ...
        'VariableNames', {'Parameter', 'Measured', 'Simulated'}));
    
    %% Nonlinear spectral fitting - OFF
    
    resultOFF = fittingTools.fitSpectrum( ...
        sigOFF, basisOFF, ppmRange, ...
        peakNames = peakNamesOFF, ...
        peakRanges = peakRangesOFF);
    
    disp(resultOFF.initialization);
    disp(resultOFF.initialization.peakTable);
    
    fprintf('Final OFF residual: %.3f%%\n', ...
        100 * resultOFF.relativeError);
    
    %% Inspect fitted parameters
    
    M = basisOFF.numMetabs;
    
    theta = resultOFF.theta;
    
    gamma = theta(1:M);
    delta = theta(M+1:2*M);
    g = theta(2*M+1);
    phi = theta(2*M+2);
    
    parameterTableOFF = table( ...
        resultOFF.metaboliteNames(:), ...
        resultOFF.concentrations(:), ...
        gamma(:), ...
        delta(:), ...
        delta(:)/sigOFF.HzPerPPM, ...
        'VariableNames', ...
        {'Metabolite', 'Coefficient', 'ExtraFWHM_Hz', ...
        'Shift_Hz', 'Shift_ppm'});
    
    disp(parameterTableOFF);
    
    fprintf('Global Gaussian FWHM: %.4f Hz\n', g);
    fprintf('Global phase: %.4f degrees\n', rad2deg(phi));
    
    
    %% Noise benchmark - OFF
    
    % Estimate noise using MRSSignal method
    [noiseVar, noiseSD] = ...
        sigOFF.estimateNoise("frequency", noiseRange);
    
    % Number of fitted spectral points
    K = numel(resultOFF.measured);
    
    % Expected and actual residual norms
    expectedNoiseNorm = sqrt(K * noiseVar);
    actualResidualNorm = norm(resultOFF.residual);
    
    % Relative noise benchmark
    noiseBenchmark = expectedNoiseNorm / ...
        norm(resultOFF.measured);
    
    noiseRatio = actualResidualNorm / expectedNoiseNorm;
    
    fprintf('Estimated noise benchmark: %.3f%%\n', ...
        100 * noiseBenchmark);
    
    fprintf('Actual residual: %.3f%%\n', ...
        100 * resultOFF.relativeError);
    
    fprintf('Residual / Noise ratio: %.3f\n', ...
        noiseRatio);
    
    %% Nonlinear spectral fitting - ON

    resultON = fittingTools.fitSpectrum( ...
        sigON, basisON, ppmRange, ...
        peakNames = peakNamesON, ...
        peakRanges = peakRangesON);
    
    disp(resultON.initialization);
    disp(resultON.initialization.peakTable);
    
    fprintf('Final ON residual: %.3f%%\n', ...
        100 * resultON.relativeError);
        
    interactiveMRSFit( ...
        basisON.getBasisMatrix("time"), ...
        sigON.timeAxis, ...
        resultON.mask, ...
        resultON.ppm, ...
        resultON.measured, ...
        resultON.metaboliteNames, ...
        resultON.theta, ...
        resultON.concentrations, ...
        resultON.beta);
    
    %% Inspect fitted parameters
    
    M = basisON.numMetabs;
    
    theta = resultON.theta;
    
    gamma = theta(1:M);
    delta = theta(M+1:2*M);
    g = theta(2*M+1);
    phi = theta(2*M+2);
    
    parameterTableON = table( ...
        resultON.metaboliteNames(:), ...
        resultON.concentrations(:), ...
        gamma(:), ...
        delta(:), ...
        delta(:)/sigON.HzPerPPM, ...
        'VariableNames', ...
        {'Metabolite', 'Coefficient', 'ExtraFWHM_Hz', ...
        'Shift_Hz', 'Shift_ppm'});
    
    disp(parameterTableON);
    
    fprintf('Global Gaussian FWHM: %.4f Hz\n', g);
    fprintf('Global phase: %.4f degrees\n', rad2deg(phi));
    
    
    %% Full nonlinear joint fitting
    
    resultJoint = fittingTools.fitJointSpectrum( ...
        sigOFF, basisOFF, sigON, basisON, ...
        resultOFF, resultON);
    
    fprintf('\nFinal joint residual: %.3f%%\n', ...
        100 * resultJoint.relativeError);
    
    fprintf('OFF residual within joint fit: %.3f%%\n', ...
        100 * resultJoint.OFF.relativeError);
    
    fprintf('ON residual within joint fit: %.3f%%\n', ...
        100 * resultJoint.ON.relativeError);
    
    disp(table( ...
        resultOFF.metaboliteNames(:), ...
        resultOFF.concentrations(:), ...
        resultON.concentrations(:), ...
        resultJoint.concentrations(:), ...
        'VariableNames', ...
        {'Metabolite', 'OFF', 'ON', 'Joint'}));
    
    independentResidual = ...
        norm([resultOFF.residual; resultON.residual]) / ...
        norm([resultOFF.measured; resultON.measured]);
    
    fprintf('Combined independent residual: %.3f%%\n', ...
        100 * independentResidual);
    
    fprintf('Joint residual: %.3f%%\n', ...
        100 * resultJoint.relativeError);
    
    %% Visualize joint fit - OFF
    
    ROFF = resultJoint.OFF;
    
    interactiveMRSFit( ...
        basisOFF.getBasisMatrix("time"), ...
        sigOFF.timeAxis, ...
        ROFF.mask, ...
        ROFF.ppm, ...
        ROFF.measured, ...
        ROFF.metaboliteNames, ...
        ROFF.theta, ...
        ROFF.concentrations, ...
        ROFF.beta);
    
    %% Visualize joint fit - ON
    
    RON = resultJoint.ON;
    
    interactiveMRSFit( ...
        basisON.getBasisMatrix("time"), ...
        sigON.timeAxis, ...
        RON.mask, ...
        RON.ppm, ...
        RON.measured, ...
        RON.metaboliteNames, ...
        RON.theta, ...
        RON.concentrations, ...
        RON.beta);
    
    %% CRLB - Extract fitted Jacobians
    
    [~, ~, ~, ~, ~, BfitJoint] = ...
        fittingTools.profiledResidualJoint( ...
        resultJoint.theta, ...
        basisOFF.getBasisMatrix("time"), ...
        basisON.getBasisMatrix("time"), ...
        sigOFF.timeAxis, ...
        resultJoint.mask, ...
        resultOFF.measured, ...
        resultON.measured, ...
        resultJoint.concentrations, ...
        resultJoint.beta);
    
    K = numel(resultOFF.measured);
    
    J_OFF = BfitJoint(1:K, :);
    J_ON = BfitJoint(K+1:end, :);
    
    J_JOINT = [J_OFF; J_ON];
    
    fprintf('OFF Jacobian: %d x %d\n', size(J_OFF));
    fprintf('ON Jacobian: %d x %d\n', size(J_ON));
    fprintf('Joint Jacobian: %d x %d\n', size(J_JOINT));
    
    %% CRLB - Noise estimation
    
    [noiseVarOFF, ~] = ...
        sigOFF.estimateNoise("frequency", noiseRange);
    
    [noiseVarON, ~] = ...
        sigON.estimateNoise("frequency", noiseRange);
    
    fprintf('OFF noise variance: %.6e\n', noiseVarOFF);
    fprintf('ON noise variance: %.6e\n', noiseVarON);
    fprintf('ON/OFF variance ratio: %.4f\n', ...
        noiseVarON / noiseVarOFF);
    
    %% Conditional CRLB - Fisher information
    
    metaboliteNames = resultJoint.metaboliteNames(:);
    
    % Identify nonzero basis columns in ON
    activeON = any(abs(J_ON) > 0, 1);
    
    disp("Inactive ON metabolites:");
    disp(metaboliteNames(~activeON));
    
    % Fisher information matrices
    F_OFF = statisticalTools.fisherInformation( ...
        J_OFF, noiseVarOFF);
    
    F_ON = statisticalTools.fisherInformation( ...
        J_ON, noiseVarON);
    
    F_JOINT = F_OFF + F_ON;
    
    % Equal acquisition time comparison
    F_JOINT_equal = F_JOINT / 2;
    
    % CRLB covariance matrices
    C_OFF = statisticalTools.crlb(F_OFF);
    
    C_JOINT = statisticalTools.crlb(F_JOINT);
    
    C_JOINT_equal = statisticalTools.crlb(F_JOINT_equal);
    
    % ON: invert only the identifiable subset
    C_ON = nan(size(F_ON));
    
    C_ON(activeON, activeON) = ...
        statisticalTools.crlb(F_ON(activeON, activeON));
    
    %% Conditional CRLB - Results
    
    idxGlu = find(metaboliteNames == "Glu");
    idxGln = find(metaboliteNames == "Gln");
    
    idx = [idxGlu, idxGln];
    w = [1; 1];
    
    covMatrices = {C_OFF, C_ON, C_JOINT, C_JOINT_equal};
    
    SD = zeros(3, numel(covMatrices));
    
    for k = 1:numel(covMatrices)
    
        C = covMatrices{k};
    
        SD(1,k) = sqrt(C(idxGlu, idxGlu));
        SD(2,k) = sqrt(C(idxGln, idxGln));
        SD(3,k) = sqrt(w' * C(idx,idx) * w);
    
    end
    
    disp(array2table(SD, ...
        'RowNames', {'Glu', 'Gln', 'Glx'}, ...
        'VariableNames', ...
        {'OFF', 'ON', 'JOINT', 'JOINT_equal'}));
    
    % Relative estimation uncertainty compared to OFF
    SD_ratio = SD ./ SD(:,1);
    
    disp("CRLB SD ratios relative to OFF:");
    
    disp(array2table(SD_ratio, ...
        'RowNames', {'Glu', 'Gln', 'Glx'}, ...
        'VariableNames', ...
        {'OFF', 'ON', 'JOINT', 'JOINT_equal'}));
    
    
    %% Plot Joint post-fit basis
    
    resultsEval = resultJoint;
    
    names = ["Glu", "Gln"];
    idx = ismember(resultsEval.metaboliteNames, names);
    
    figure;
    tiledlayout(2,1);
    
    nexttile;
    plot(resultsEval.OFF.ppm, abs(J_OFF(:,idx)));
    set(gca, 'XDir', 'reverse');
    legend(resultsEval.metaboliteNames(idx));
    title('Joint post-fit OFF');
    
    nexttile;
    plot(resultsEval.ON.ppm, abs(J_ON(:,idx)));
    set(gca, 'XDir', 'reverse')
    legend(resultsEval.metaboliteNames(idx));
    title('Joint post-fit ON');
    
    %% Plot seperate post-fit basis
    
    [~,~,~,~,~,BpostOFF] = fittingTools.profiledResidual( ...
        resultOFF.theta, basisOFF.getBasisMatrix("time"), ...
        sigOFF.timeAxis, resultOFF.mask, resultOFF.measured, ...
        resultOFF.concentrations, resultOFF.beta);
    
    [~,~,~,~,~,BpostON] = fittingTools.profiledResidual( ...
        resultON.theta, basisON.getBasisMatrix("time"), ...
        sigON.timeAxis, resultON.mask, resultON.measured, ...
        resultON.concentrations, resultON.beta);
    
    names = ["Glu", "Gln"];
    idx = ismember(resultOFF.metaboliteNames, names);
    
    figure;
    tiledlayout(2,1);
    
    nexttile;
    plot(resultOFF.ppm, abs(BpostOFF(:,idx)));
    set(gca, 'XDir', 'reverse');
    legend(resultOFF.metaboliteNames(idx));
    title('Independent post-fit OFF');
    
    nexttile;
    plot(resultON.ppm, abs(BpostON(:,idx)));
    set(gca, 'XDir', 'reverse');
    legend(resultON.metaboliteNames(idx));
    title('Independent post-fit ON');

    %% Full-measurement concentration distributions

    S = load(fullfile(workingDir, ...
        "FullFitResults_WarmStart_10Cycles.mat"));

    assert(S.numParts == 1);
    assert(all(S.completed));

    metNames = ["Glu", "Gln", "Glx"];
    numBins = 20;

    figure;
    tiledlayout(1,3);
    
    for k = 1:3
    
        ax = nexttile;
    
        xOFF = squeeze(S.concOFF(k,1,:));
        xJoint = squeeze(S.concJoint(k,1,:));
    
        combined = [xOFF; xJoint];
    
        edges = linspace(min(combined), ...
            max(combined), numBins+1);
    
        hOFF = histogram(ax, xOFF, edges, ...
            'FaceColor', [0.2 0.5 0.8], ...
            'FaceAlpha', 0.5);
    
        hold(ax, 'on');
    
        hJoint = histogram(ax, xJoint, edges, ...
            'FaceColor', [0.9 0.5 0.2], ...
            'FaceAlpha', 0.5);
    
        xlabel(ax, 'Concentration coefficient');
        ylabel(ax, 'Measurement count');
        title(ax, metNames(k));
    
        legend(ax, [hOFF, hJoint], ...
            {'OFF', 'Joint'}, ...
            'Location', 'northeast', ...
            'Visible', 'on');
    
        grid(ax, 'on');
    
    end
    
    sgtitle('Full-measurement concentration distributions');

    %% Split Glu basis functions
    
    idxOFF = find(basisOFF.metNames == "Glu");
    idxON = find(basisON.metNames == "Glu");

    gluOFF = basisOFF.signals(idxOFF);
    gluON = basisON.signals(idxON);

    splitPPM = 3.0;
    transitionWidth = 0.2;

    ppm = gluOFF.ppmAxis(:);

    assert(isequal(ppm, gluON.ppmAxis(:)));

    % Construct smooth complementary windows
    u = (ppm - (splitPPM - transitionWidth/2)) ...
        / transitionWidth;

    u = min(max(u, 0), 1);

    wHigh = 0.5 - 0.5*cos(pi*u);
    wLow = 1 - wHigh;

    % Original complex spectra
    B = [gluOFF.spectrum(:), gluON.spectrum(:)];

    % Split each spectrum
    Bhigh = B .* wHigh;
    Blow = B .* wLow;

    % Validate reconstruction
    reconstructionError = vecnorm(B - Bhigh - Blow) ...
        ./ vecnorm(B);

    disp(reconstructionError);

    %% Inspect split Glu spectra

    figure;
    tiledlayout(2,1);

    labels = ["OFF", "ON"];

    for k = 1:2

        ax = nexttile;

        h1 = plot(ppm, abs(Bhigh(:,k)), ...
            'LineWidth', 1.5);

        hold on;

        h2 = plot(ppm, abs(Blow(:,k)), ...
            'LineWidth', 1.5);

        xline(splitPPM, '--');

        set(gca, 'XDir', 'reverse');
        xlim([1.5, 4.2]);

        legend(ax, [h1, h2], ...
            {'Glu 3.7', 'Glu 2.5'}, ...
            'Visible', 'on');

        xlabel('Chemical shift [ppm]');
        ylabel('Magnitude');
        title(labels(k));
        grid on;

    end

    %% Convert split Glu spectra to FIDs

    fidHigh = ifft(ifftshift(Bhigh, 1), [], 1);
    fidLow = ifft(ifftshift(Blow, 1), [], 1);

    fidOriginal = [gluOFF.fid(:), gluON.fid(:)];

    % Validate time-domain reconstruction
    fidError = vecnorm(fidOriginal - fidHigh - fidLow) ...
        ./ vecnorm(fidOriginal);

    disp(fidError);

    %% Inspect split Glu FIDs

    t = gluOFF.timeAxis(:);

    figure;
    tiledlayout(2,1);

    for k = 1:2

        nexttile;

        plot(t, abs(fidOriginal(:,k)), '--');
        hold on;
        plot(t, abs(fidHigh(:,k)));
        plot(t, abs(fidLow(:,k)));

        xlabel('Time [s]');
        ylabel('Magnitude');

        legend('Original Glu', 'Glu 3.7', 'Glu 2.5', ...
            'Visible', 'on');

        title(labels(k));
        grid on;

    end


 