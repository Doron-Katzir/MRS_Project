clear;
close all;
clc;

%% Configuration

workingDir = "C:\Users\User\Documents\Thesis_Lab\MRS_Project\" + ...
    "MegaPRESS";

filePath = fullfile(workingDir, "Data\MPDataExport.mat");

referencePPM = 4.7;

%% Load dataset

dataset = dataTools.loadDataset(filePath);

%% Extract measurement

measurement = dataTools.extractMeasurement(dataset, 1, ...
    isMegaPRESS = true, ...
    referencePPM = referencePPM, ...
    includeWater = true, ...
    createSignals = true);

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

sigOFF.plot();
hold on;
sigON.plot();
sigDIFF.plot();

xlim([0.5, 4.5]);

legend('OFF', 'ON', 'DIFF');
title('MEGA-PRESS spectra');


%% Load matched basis functions

basisDir = fullfile(workingDir, "Basis_Measured");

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