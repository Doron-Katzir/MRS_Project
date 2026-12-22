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

%% Parallel experiment configuration

numWorkers = 2;

outputFile = fullfile(workingDir, ...
    "SplitHalfResults_Parallel_Test.mat");

checkpointDir = fullfile(workingDir, ...
    "SplitHalfCheckpoints_Parallel_Test");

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

measurementIndices = [33, 42];
numMeasurements = numel(measurementIndices);

%% Check existing checkpoints

checkpointFiles = fullfile(checkpointDir, ...
    compose("Measurement_%03d.mat", measurementIndices));

pending = find(~isfile(checkpointFiles));

fprintf('%d out of %d measurements require fitting.\n', ...
    numel(pending), numMeasurements);

%% Prepare signals serially

signalsOFF = cell(numel(pending), 2);
signalsON = cell(numel(pending), 2);

for k = 1:numel(pending)

    m = pending(k);
    measurementIdx = measurementIndices(m);

    % Define split-half groups
    numSets = size(dataset.metabProc(measurementIdx).data, 6);

    assert(numSets >= 2 && mod(numSets, 2) == 0, ...
        'An even number of sets is required.');

    halfSize = numSets / 2;

    setGroups = {
        1:halfSize
        halfSize+1:numSets
        };

    % Extract both halves
    for h = 1:2

        measurement = dataTools.extractMeasurement( ...
            dataset, measurementIdx, ...
            isMegaPRESS = true, ...
            referencePPM = referencePPM, ...
            createSignals = true, ...
            setIndices = setGroups{h});

        signalsOFF{k,h} = measurement.OFF;
        signalsON{k,h} = measurement.ON;

    end

end

%% Start parallel pool

if ~isempty(pending)

    pool = gcp('nocreate');

    if isempty(pool)
        pool = parpool("Processes", numWorkers);
    end

    fprintf('Parallel workers available: %d\n', ...
        pool.NumWorkers);

end

%% Parallel split-half experiment

batchTimer = tic;

parfor (k = 1:numel(pending), numWorkers)

    m = pending(k);
    measurementIdx = measurementIndices(m);

    measurementTimer = tic;

    % Local results for this measurement
    localOFF = nan(3, 2);
    localJoint = nan(3, 2);
    localResults = cell(1, 2);

    offHalves = signalsOFF(k,:);
    onHalves = signalsON(k,:);

    %% Fit both halves

    for h = 1:2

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

concOFF = nan(3, 2, numMeasurements);
concJoint = nan(3, 2, numMeasurements);

fitResults = cell(numMeasurements, 2);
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
    'measurementIndices', 'completed');

%% Display residuals

for m = find(completed).'

    for h = 1:2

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