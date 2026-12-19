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

measurementIdx = 1;

%% Load dataset and basis functions

dataset = dataTools.loadDataset(filePath);

basisOFF = basisTools.loadBasis( ...
    fullfile(basisDir, "editOFF.basis"));

basisON = basisTools.loadBasis( ...
    fullfile(basisDir, "editON.basis"));

%% Define split-half groups

numSets = size(dataset.metabProc(measurementIdx).data, 6);

assert(numSets >= 2 && mod(numSets, 2) == 0, ...
    'An even number of acquisition sets is required.');

halfSize = numSets / 2;

setGroups = {
    1:halfSize
    halfSize+1:numSets
    };

%% Fit each half independently

for h = 1:numel(setGroups)

    fprintf('\n===== HALF %d =====\n', h);

    % Extract selected acquisitions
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

    % Store results
    halfResults(h).OFF = resultOFF;
    halfResults(h).ON = resultON;
    halfResults(h).Joint = resultJoint;

end

%% Extract Glu, Gln and Glx

names = halfResults(1).OFF.metaboliteNames;

idxGlu = find(names == "Glu");
idxGln = find(names == "Gln");

idxTarget = [idxGlu; idxGln];

concOFF = zeros(3, 2);
concJoint = zeros(3, 2);

for h = 1:2

    cOFF = halfResults(h).OFF.concentrations;
    cJoint = halfResults(h).Joint.concentrations;

    concOFF(:,h) = [
        cOFF(idxGlu)
        cOFF(idxGln)
        sum(cOFF(idxTarget))
        ];

    concJoint(:,h) = [
        cJoint(idxGlu)
        cJoint(idxGln)
        sum(cJoint(idxTarget))
        ];

end

%% Display results

disp(table( ...
    ["Glu"; "Gln"; "Glx"], ...
    concOFF(:,1), concOFF(:,2), ...
    concJoint(:,1), concJoint(:,2), ...
    'VariableNames', ...
    {'Metabolite', ...
    'OFF_Half1', 'OFF_Half2', ...
    'Joint_Half1', 'Joint_Half2'}));