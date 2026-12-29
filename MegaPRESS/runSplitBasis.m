clear;
close all;
clc;

%% Configuration

workingDir = "C:\Users\User\Documents\Thesis_Lab\MRS_Project\" + ...
    "MegaPRESS";

basisDir = fullfile(workingDir, "Basis_Measured");

fitResultsFile = fullfile(workingDir, ...
    "FullFitResults_WarmStart_10Cycles.mat");

measurementIdx = 42;

splitPPM = 3.0;
transitionWidth = 0.2;

%% Load saved results

S = load(fitResultsFile);

assert(S.numParts == 1);
assert(all(S.completed));

%% Load basis functions

basisOFF = basisTools.loadBasis( ...
    fullfile(basisDir, "editOFF.basis"));

basisON = basisTools.loadBasis( ...
    fullfile(basisDir, "editON.basis"));

%% Select measurement for individual demonstration

m = find(S.measurementIndices == measurementIdx);

assert(isscalar(m));

resultOFF = S.fitResults{m,1}.OFF;
resultON = S.fitResults{m,1}.ON;

   %% Validate standalone linear fitting

    results = {resultOFF, resultON};
    bases = {basisOFF, basisON};
    labels = ["OFF", "ON"];

    postFitBases = cell(1,2);

    for k = 1:2

        R = results{k};
        basis = bases{k};

        % Extract post-fit basis functions
        [~,~,~,~,~,Bpost] = ...
            fittingTools.profiledResidual( ...
            R.theta, ...
            basis.getBasisMatrix("time"), ...
            basis.timeAxis, ...
            R.mask, R.measured, ...
            R.concentrations, R.beta);

        postFitBases{k} = Bpost;

        % Repeat linear fitting
        [cHat, betaHat, sHat] = ...
            fitFixedBasis(Bpost, R.measured);

        % Compare with original results
        concentrationError = ...
            norm(cHat-R.concentrations(:)) ...
            / norm(R.concentrations);

        spectrumError = ...
            norm(sHat-R.fitted(:)) ...
            / norm(R.fitted);

        newResidual = norm(R.measured(:)-sHat) ...
            / norm(R.measured);

        fprintf('\n%s\n', labels(k));

        fprintf('Concentration discrepancy: %.3e\n', ...
            concentrationError);

        fprintf('Spectrum discrepancy: %.3e\n', ...
            spectrumError);

        fprintf('Original residual: %.4f%%\n', ...
            100*R.relativeError);

        fprintf('Standalone residual: %.4f%%\n', ...
            100*newResidual);

    end

    %% Split Glu - conditional fitting

    splitPPM = 3.0;
    transitionWidth = 0.2;

    splitResults = cell(1,2);
    gluCoefficients = nan(3,2);

    for k = 1:2

        R = results{k};
        Bpost = postFitBases{k};

        names = R.metaboliteNames(:);
        idx = find(names == "Glu");

        % Construct complementary windows
        ppm = R.ppm(:);

        u = (ppm - (splitPPM-transitionWidth/2)) ...
            / transitionWidth;

        u = min(max(u,0),1);
        wHigh = 0.5 - 0.5*cos(pi*u);

        % Split Glu
        bLow = Bpost(:,idx) .* (1-wHigh);
        bHigh = Bpost(:,idx) .* wHigh;

        % Replace Glu with two basis columns
        Bsplit = [Bpost(:,1:idx-1), ...
            bLow, bHigh, ...
            Bpost(:,idx+1:end)];

        splitNames = [names(1:idx-1);
            "Glu_2.5";
            "Glu_3.7";
            names(idx+1:end)];

        % Estimate concentrations and baseline
        [cHat, betaHat, sHat] = ...
            fitFixedBasis(Bsplit, R.measured);

        relativeError = norm(R.measured(:)-sHat) ...
            / norm(R.measured);

        % Store experimental results
        splitResults{k} = struct( ...
            'metaboliteNames', splitNames, ...
            'concentrations', cHat, ...
            'beta', betaHat, ...
            'fitted', sHat, ...
            'relativeError', relativeError);

        gluCoefficients(:,k) = [
            R.concentrations(idx)
            cHat(idx)
            cHat(idx+1)
            ];

        fprintf('\n%s\n', labels(k));
        fprintf('Original residual: %.4f%%\n', ...
            100*R.relativeError);
        fprintf('Split residual: %.4f%%\n', ...
            100*relativeError);

    end

    %% Compare Glu coefficients

    ratio = gluCoefficients(:,2) ./ gluCoefficients(:,1);
    ratio(gluCoefficients(:,1) == 0) = NaN;

    disp(table( ...
        ["Original Glu"; "Glu 2.5"; "Glu 3.7"], ...
        gluCoefficients(:,1), ...
        gluCoefficients(:,2), ...
        ratio, ...
        'VariableNames', ...
        {'Component','OFF','ON','ON_OFF_Ratio'}));

    %% Plot split Glu concentration results

    componentNames = ["Original Glu", "Glu 2.5", "Glu 3.7"];

    figure;
    tiledlayout(1,2);

    % Concentration coefficients
    ax = nexttile;

    h = bar(gluCoefficients * 1e6, 'grouped');

    xticks(1:3);
    xticklabels(componentNames);

    ylabel('Coefficient (10^{-6})');
    title('Glu concentration estimates');

    legend(ax, h, {'OFF','ON'}, ...
        'Location','best', 'Visible','on');

    grid on;

    % ON/OFF ratios
    nexttile;

    ratio = gluCoefficients(:,2) ./ gluCoefficients(:,1);
    ratio(gluCoefficients(:,1) == 0) = NaN;

    bar(ratio);
    hold on;

    yline(1, '--', 'Equal estimates');

    xticks(1:3);
    xticklabels(componentNames);

    ylabel('ON/OFF coefficient ratio');
    title('Regional Glu discrepancy');

    grid on;

    %% Compare original and split Glu contributions

    figure;
    tiledlayout(2,1);

    for k = 1:2

        R = results{k};
        Bpost = postFitBases{k};
        RS = splitResults{k};

        idx = find(R.metaboliteNames == "Glu");

        ppm = R.ppm(:);

        % Complementary splitting windows
        u = (ppm - (splitPPM-transitionWidth/2)) ...
            / transitionWidth;

        u = min(max(u,0),1);
        wHigh = 0.5 - 0.5*cos(pi*u);

        % Original Glu contribution
        bGlu = Bpost(:,idx);

        originalGlu = bGlu * R.concentrations(idx);

        % Split Glu contribution
        splitGlu = ...
            bGlu .* (1-wHigh) * RS.concentrations(idx) + ...
            bGlu .* wHigh * RS.concentrations(idx+1);

        ax = nexttile;

        h1 = plot(ppm, abs(originalGlu), ...
            'LineWidth', 1.5);

        hold on;

        h2 = plot(ppm, abs(splitGlu), ...
            'LineWidth', 1.5);

        set(gca, 'XDir', 'reverse');
        xlim([1.5, 4.2]);

        xlabel('Chemical shift [ppm]');
        ylabel('Magnitude');

        title(labels(k) + " - Fitted Glu contribution");

        legend(ax, [h1,h2], ...
            {'Shared coefficient','Split coefficients'}, ...
            'Visible','on');

        grid on;

    end

    %% Split Glu across all full measurements

    S = load(fullfile(workingDir, ...
        "FullFitResults_WarmStart_10Cycles.mat"));
    
    assert(S.numParts == 1);
    assert(all(S.completed));
    
    N = numel(S.measurementIndices);
    
    bases = {basisOFF, basisON};
    
    % Dimensions: Glu component x OFF/ON x measurement
    allGluCoefficients = nan(3,2,N);
    
    allOriginalResidual = nan(N,2);
    allSplitResidual = nan(N,2);
    
    for m = 1:N
    
        Rfull = S.fitResults{m,1};
        results = {Rfull.OFF, Rfull.ON};
    
        for k = 1:2
    
            R = results{k};
            basis = bases{k};
    
            % Retrieve the post-fit basis
            [~,~,~,~,~,Bpost] = ...
                fittingTools.profiledResidual( ...
                R.theta, ...
                basis.getBasisMatrix("time"), ...
                basis.timeAxis, ...
                R.mask, R.measured, ...
                R.concentrations, R.beta);
    
            % Validate reproduction of the original fit
            [~,~,sRef] = ...
                fitFixedBasis(Bpost, R.measured);
    
            reconstructionError = ...
                norm(sRef-R.fitted(:)) ...
                / norm(R.fitted);
    
            assert(reconstructionError < 1e-8, ...
                'Original fit reconstruction failed.');
    
            % Locate Glu
            idx = find(R.metaboliteNames == "Glu");
    
            assert(isscalar(idx));
    
            % Complementary windows
            ppm = R.ppm(:);
    
            u = (ppm - (splitPPM-transitionWidth/2)) ...
                / transitionWidth;
    
            u = min(max(u,0),1);
            wHigh = 0.5 - 0.5*cos(pi*u);
    
            % Split post-fit Glu
            bLow = Bpost(:,idx) .* (1-wHigh);
            bHigh = Bpost(:,idx) .* wHigh;
    
            Bsplit = [Bpost(:,1:idx-1), ...
                      bLow, bHigh, ...
                      Bpost(:,idx+1:end)];
    
            % Linear fitting
            [cHat,~,sHat] = ...
                fitFixedBasis(Bsplit,R.measured);
    
            % Store coefficients
            allGluCoefficients(:,k,m) = [
                R.concentrations(idx)
                cHat(idx)
                cHat(idx+1)
                ];
    
            % Store residuals
            allOriginalResidual(m,k) = R.relativeError;
    
            allSplitResidual(m,k) = ...
                norm(R.measured(:)-sHat) ...
                / norm(R.measured);
    
        end
    
        fprintf('Measurement %d completed.\n', ...
            S.measurementIndices(m));
    
    end
    
    % Calculate ON/OFF ratios
    allOFF = squeeze(allGluCoefficients(:,1,:));
    allON = squeeze(allGluCoefficients(:,2,:));
    
    allRatios = allON ./ allOFF;
    allRatios(allOFF == 0) = NaN;
    
    disp('Split Glu experiment completed.');

    disp(table( ...
        ["Original Glu"; "Glu 2.5"; "Glu 3.7"], ...
        mean(allRatios,2,'omitnan'), ...
        median(allRatios,2,'omitnan'), ...
        'VariableNames', ...
        {'Component','Mean_Ratio','Median_Ratio'}));


    %% Population-level split Glu results

    figure;
    tiledlayout(1,2);

    % Distribution of ON/OFF ratios
    nexttile;

    groups = repmat((1:3).', N, 1);
    values = allRatios(:);

    valid = isfinite(values);

    boxchart(groups(valid), values(valid));
    hold on;

    yline(1, '--', 'Equal estimates');

    xticks(1:3);
    xticklabels({'Original Glu','Glu 2.5','Glu 3.7'});

    ylabel('ON/OFF coefficient ratio');
    title('Distribution across measurements');
    grid on;

    % Paired comparison between the two components
    nexttile;

    valid = all(isfinite(allRatios(2:3,:)),1);

    x = allRatios(2,valid);
    y = allRatios(3,valid);

    scatter(x,y,'filled');
    hold on;

    lim = 1.05 * max([x,y,1]);

    plot([0 lim],[0 lim],'--', ...
        'Color',[0.6 0.6 0.6]);

    xlim([0 lim]);
    ylim([0 lim]);
    axis square;

    xlabel('Glu 2.5 ON/OFF ratio');
    ylabel('Glu 3.7 ON/OFF ratio');
    title('Paired regional comparison');
    grid on;

    fprintf('Higher ratio at 3.7 ppm: %d / %d measurements\n', ...
        nnz(y>x), numel(x));
    
    %% Local functions
    
    function [cHat, betaHat, sHat] = fitFixedBasis(B, s)

    s = s(:);
    K = numel(s);

    % Construct complex linear baseline
    p = linspace(-1, 1, K).';

    Dcomplex = [ones(K,1), p, ...
        1i*ones(K,1), 1i*p];

    % Normalize basis columns
    scales = vecnorm(B, 2, 1);

    active = scales > 0;
    scales(~active) = 1;

    Bnorm = B ./ scales;

    % Convert complex problem to real problem
    A = [real(Bnorm); imag(Bnorm)];
    y = [real(s); imag(s)];

    D = [real(Dcomplex); imag(Dcomplex)];

    % Project out baseline
    Aprojected = A - D*(D\A);
    yprojected = y - D*(D\y);

    % Estimate nonnegative coefficients
    aHat = zeros(size(B,2),1);

    aHat(active) = lsqnonneg( ...
        Aprojected(:,active), yprojected);

    % Estimate baseline coefficients
    betaHat = D \ (y - A*aHat);

    % Restore original coefficient scaling
    cHat = aHat ./ scales(:);

    % Reconstruct spectrum
    sHat = B*cHat + Dcomplex*betaHat;

    end