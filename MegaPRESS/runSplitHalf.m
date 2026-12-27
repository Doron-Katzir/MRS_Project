clear;
close all;
clc;

%% Configuration

workingDir = "C:\Users\User\Documents\Thesis_Lab\MRS_Project\" + ...
    "MegaPRESS";

filePath = fullfile(workingDir, "Data\MPDataExportCoils.mat");
basisDir = fullfile(workingDir, "Basis_Measured");

referencePPM = 4.7;
ppmRange = [1.5, 4.2];

%% Experiment configuration

numParts = 1;  % 1 = full measurement, 2 = split-half

outputFile = fullfile(workingDir, ...
    "FullFitResults_WarmStart_10Cycles.mat");

checkpointDir = fullfile(workingDir, ...
    "FullFitCheckpoints_WarmStart_10Cycles");

if ~isfolder(checkpointDir)
    mkdir(checkpointDir);
end

if ~isfolder(checkpointDir)
    mkdir(checkpointDir);
end

%% Reference peaks for automatic initialization

peakNamesOFF = ["NAA"; "PCr"; "GPC"];

peakRangesOFF = [
    1.85, 2.15
    2.90, 3.12
    3.12, 3.35
    ];

peakNamesON = ["PCr"; "GPC"];

peakRangesON = [
    2.90, 3.12
    3.12, 3.35
    ];

%% Load dataset and basis functions

dataset = dataTools.loadDataset(filePath);

basisOFF = basisTools.loadBasis( ...
    fullfile(basisDir, "editOFF.basis"));

basisON = basisTools.loadBasis( ...
    fullfile(basisDir, "editON.basis"));

%% Select measurements

measurementIndices = 1:dataset.numMeasurements;
numMeasurements = numel(measurementIndices);

%% Check existing checkpoints

checkpointFiles = fullfile(checkpointDir, ...
    compose("Measurement_%03d.mat", measurementIndices));

pending = find(~isfile(checkpointFiles));

fprintf('%d out of %d measurements require fitting.\n', ...
    numel(pending), numMeasurements);

%% Prepare signals serially

signalsOFF = cell(numel(pending), numParts);
signalsON = cell(numel(pending), numParts);

for k = 1:numel(pending)

    m = pending(k);
    measurementIdx = measurementIndices(m);

    numSets = size(dataset.metabProc(measurementIdx).data, 6);

    assert(numSets >= numParts && ...
        mod(numSets, numParts) == 0, ...
        'Acquisition sets cannot be divided equally.');

    setsPerPart = numSets / numParts;

    for h = 1:numParts

        setIndices = (h-1)*setsPerPart + (1:setsPerPart);

        measurement = dataTools.extractMeasurement( ...
            dataset, measurementIdx, ...
            isMegaPRESS = true, ...
            referencePPM = referencePPM, ...
            createSignals = true, ...
            setIndices = setIndices);

        signalsOFF{k,h} = measurement.OFF;
        signalsON{k,h} = measurement.ON;

    end

end

%% Close parallel pool for serial benchmark

pool = gcp('nocreate');

if ~isempty(pool)
    delete(pool);
end

%% Parallel split-half experiment

batchTimer = tic;

for k = 1:numel(pending)

    m = pending(k);
    measurementIdx = measurementIndices(m);

    measurementTimer = tic;

    % Local results for this measurement
    localOFF = nan(3, numParts);
    localJoint = nan(3, numParts);
    localResults = cell(1, numParts);

    offHalves = signalsOFF(k,:);
    onHalves = signalsON(k,:);

    %% Fit both halves

    for h = 1:numParts

        fprintf('Measurement %d | Half %d\n', ...
            measurementIdx, h);

        sigOFF = offHalves{h};
        sigON = onHalves{h};

        % Independent OFF fit
        resultOFF = fittingTools.fitSpectrum( ...
            sigOFF, basisOFF, ppmRange, ...
            peakNames = peakNamesOFF, ...
            peakRanges = peakRangesOFF);

        % Independent ON fit
        resultON = fittingTools.fitSpectrum( ...
            sigON, basisON, ppmRange, ...
            peakNames = peakNamesON, ...
            peakRanges = peakRangesON);

        % Confirm automatic initialization was used
        assert(resultOFF.initialization.mode == "automatic");
        assert(resultON.initialization.mode == "automatic");

        % Joint fit
        resultJoint = fittingTools.fitJointSpectrum( ...
            sigOFF, basisOFF, sigON, basisON, ...
            resultOFF, resultON);

        % Store complete fitting results
        localResults{h} = struct( ...
            'OFF', resultOFF, ...
            'ON', resultON, ...
            'Joint', resultJoint);

        %% Extract Glu, Gln and Glx

        names = resultOFF.metaboliteNames(:);

        assert(isequal(names, ...
            resultJoint.metaboliteNames(:)));

        idxGlu = find(names == "Glu");
        idxGln = find(names == "Gln");

        assert(isscalar(idxGlu) && isscalar(idxGln));

        cOFF = resultOFF.concentrations;
        cJoint = resultJoint.concentrations;

        localOFF(:,h) = [
            cOFF(idxGlu)
            cOFF(idxGln)
            cOFF(idxGlu) + cOFF(idxGln)
            ];

        localJoint(:,h) = [
            cJoint(idxGlu)
            cJoint(idxGln)
            cJoint(idxGlu) + cJoint(idxGln)
            ];

    end

    %% Save completed measurement

    record = struct();

    record.measurementIdx = measurementIdx;
    record.concOFF = localOFF;
    record.concJoint = localJoint;
    record.fitResults = localResults;
    record.elapsedSeconds = toc(measurementTimer);

    saveMeasurementCheckpoint(checkpointFiles(m), record);

    fprintf('Measurement %d completed in %.1f seconds.\n', ...
        measurementIdx, record.elapsedSeconds);

end

fprintf('\nBatch fitting runtime: %.1f seconds.\n', ...
    toc(batchTimer));

%% Collect results from checkpoints

concOFF = nan(3, numParts, numMeasurements);
concJoint = nan(3, numParts, numMeasurements);

fitResults = cell(numMeasurements, numParts);
completed = false(numMeasurements, 1);

for m = 1:numMeasurements

    if ~isfile(checkpointFiles(m))
        continue;
    end

    S = load(checkpointFiles(m), 'record');

    record = S.record;

    assert(record.measurementIdx == measurementIndices(m));

    concOFF(:,:,m) = record.concOFF;
    concJoint(:,:,m) = record.concJoint;

    fitResults(m,:) = record.fitResults;

    completed(m) = true;

end

%% Save combined results

save(outputFile, ...
    'concOFF', 'concJoint', 'fitResults', ...
    'measurementIndices', 'completed', 'numParts');

%% Display residuals

for m = find(completed).'

    for h = 1:numParts

        R = fitResults{m,h};

        fprintf(['Measurement %d | Half %d | ' ...
            'OFF: %.2f%% | ON: %.2f%% | Joint: %.2f%%\n'], ...
            measurementIndices(m), h, ...
            100 * R.OFF.relativeError, ...
            100 * R.ON.relativeError, ...
            100 * R.Joint.relativeError);

    end

end

fprintf('\nCompleted measurements: %d / %d\n', ...
    nnz(completed), numMeasurements);

disp('Split-half experiment completed.');

%% Split-half reproducibility

S = load(fullfile(workingDir, ...
    "SplitHalfResults_WarmStart_10Cycles.mat"));

assert(all(S.completed));
assert(size(S.concOFF, 2) == 2);

metNames = ["Glu"; "Gln"; "Glx"];

rOFF = nan(3,1);
rJoint = nan(3,1);

for k = 1:3

    xOFF = squeeze(S.concOFF(k,1,:));
    yOFF = squeeze(S.concOFF(k,2,:));

    xJoint = squeeze(S.concJoint(k,1,:));
    yJoint = squeeze(S.concJoint(k,2,:));

    R = corrcoef(xOFF, yOFF);
    rOFF(k) = R(1,2);

    R = corrcoef(xJoint, yJoint);
    rJoint(k) = R(1,2);

    maxVal = 1.05 * max( ...
        [xOFF; yOFF; xJoint; yJoint]);

    figure;
    tiledlayout(1,2);

    % OFF
    nexttile;
    scatter(xOFF, yOFF, 'filled');
    hold on;
    plot([0 maxVal], [0 maxVal], '--', ...
        'Color', [0.6 0.6 0.6]);

    axis square;
    xlim([0 maxVal]);
    ylim([0 maxVal]);
    grid on;

    xlabel('First half coefficient');
    ylabel('Second half coefficient');
    title(sprintf('%s - OFF | r = %.3f', ...
        metNames(k), rOFF(k)));

    % Joint
    nexttile;
    scatter(xJoint, yJoint, 'filled');
    hold on;
    plot([0 maxVal], [0 maxVal], '--', ...
        'Color', [0.6 0.6 0.6]);

    axis square;
    xlim([0 maxVal]);
    ylim([0 maxVal]);
    grid on;

    xlabel('First half coefficient');
    ylabel('Second half coefficient');
    title(sprintf('%s - Joint | r = %.3f', ...
        metNames(k), rJoint(k)));

end

disp(table(metNames, rOFF, rJoint, ...
    rJoint-rOFF, ...
    'VariableNames', ...
    {'Metabolite','OFF','Joint','Improvement'}));

%% Local checkpoint-saving function

function saveMeasurementCheckpoint(fileName, record)

    assert(~isfile(fileName), ...
        'Checkpoint already exists.');

    % Save to a temporary file first
    tempFile = [tempname(char(fileparts(fileName))), '.mat'];

    save(tempFile, 'record');

    % Rename only after saving succeeds
    [success, message] = movefile(tempFile, char(fileName));

    assert(success, message);

end