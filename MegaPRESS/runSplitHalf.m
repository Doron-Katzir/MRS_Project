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

outputFile = fullfile(workingDir, "SplitHalfResults.mat");

%% Load dataset and basis functions

dataset = dataTools.loadDataset(filePath);

basisOFF = basisTools.loadBasis( ...
    fullfile(basisDir, "editOFF.basis"));

basisON = basisTools.loadBasis( ...
    fullfile(basisDir, "editON.basis"));

%% Select measurements

measurementIndices = 1:dataset.numMeasurements;
numMeasurements = numel(measurementIndices);


%% Preallocate results

% Dimensions: metabolite x half x measurement
% Metabolites: [Glu, Gln, Glx]

concOFF = nan(3, 2, numMeasurements);
concJoint = nan(3, 2, numMeasurements);

fitResults = cell(numMeasurements, 2);
completed = false(numMeasurements, 1);

%% Split-half experiment

for m = 1:numMeasurements

    measurementIdx = measurementIndices(m);

    fprintf('\n===== MEASUREMENT %d / %d =====\n', ...
        m, numMeasurements);

    % Define split-half groups
    numSets = size(dataset.metabProc(measurementIdx).data, 6);

    assert(numSets >= 2 && mod(numSets, 2) == 0, ...
        'An even number of sets is required.');

    halfSize = numSets / 2;

    setGroups = {
        1:halfSize
        halfSize+1:numSets
        };

    %% Fit each half independently

    for h = 1:2

        fprintf('\n===== HALF %d =====\n', h);

        % Extract measurement
        measurement = dataTools.extractMeasurement( ...
            dataset, measurementIdx, ...
            isMegaPRESS = true, ...
            referencePPM = referencePPM, ...
            createSignals = true, ...
            setIndices = setGroups{h});

        sigOFF = measurement.OFF;
        sigON = measurement.ON;

        % Independent fits
        resultOFF = fittingTools.fitSpectrum( ...
            sigOFF, basisOFF, ppmRange);

        resultON = fittingTools.fitSpectrum( ...
            sigON, basisON, ppmRange);

        % Joint fit
        resultJoint = fittingTools.fitJointSpectrum( ...
            sigOFF, basisOFF, sigON, basisON, ...
            resultOFF, resultON);

        % Store complete results
        fitResults{m,h} = struct( ...
            'OFF', resultOFF, ...
            'ON', resultON, ...
            'Joint', resultJoint);

        %% Extract Glu, Gln and Glx

        names = resultOFF.metaboliteNames(:);

        assert(isequal(names, resultJoint.metaboliteNames(:)));

        idxGlu = find(names == "Glu");
        idxGln = find(names == "Gln");

        assert(isscalar(idxGlu) && isscalar(idxGln));

        cOFF = resultOFF.concentrations;
        cJoint = resultJoint.concentrations;

        concOFF(:,h,m) = [
            cOFF(idxGlu)
            cOFF(idxGln)
            cOFF(idxGlu) + cOFF(idxGln)
            ];

        concJoint(:,h,m) = [
            cJoint(idxGlu)
            cJoint(idxGln)
            cJoint(idxGlu) + cJoint(idxGln)
            ];

    end

    %% Display current measurement results

    disp(table( ...
        ["Glu"; "Gln"; "Glx"], ...
        concOFF(:,1,m), concOFF(:,2,m), ...
        concJoint(:,1,m), concJoint(:,2,m), ...
        'VariableNames', ...
        {'Metabolite', ...
         'OFF_Half1', 'OFF_Half2', ...
         'Joint_Half1', 'Joint_Half2'}));

    %% Save progress

    completed(m) = true;

    save(outputFile, ...
        'concOFF', 'concJoint', 'fitResults', ...
        'measurementIndices', 'completed');

end

disp('Split-half experiment completed.');