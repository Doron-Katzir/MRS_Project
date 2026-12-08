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

%% Load basis functions

basisOFF = basisTools.loadBasis(fullfile(workingDir, "editOFF.basis"));
basisON = basisTools.loadBasis(fullfile(workingDir, "editON.basis"));


%% Validate MRSBasis functionality

% Dependent properties
assert(basisOFF.numMetabs == 3);
assert(basisOFF.numPts == 512);
assert(numel(basisOFF.ppmAxis) == 512);
assert(numel(basisOFF.timeAxis) == 512);

% Metabolite selection
selectedMetabs = ["Glu", "Gln"];

basisOFF_Glx = basisOFF.selectMetabolites(selectedMetabs);
basisON_Glx = basisON.selectMetabolites(selectedMetabs);

assert(basisOFF_Glx.numMetabs == 2);
assert(isequal(basisOFF_Glx.metNames, selectedMetabs));
assert(basisOFF.numMetabs == 3);

% Matrix extraction
B_OFF = basisOFF_Glx.getBasisMatrix("frequency");
B_ON = basisON_Glx.getBasisMatrix("frequency");

B_OFF_time = basisOFF_Glx.getBasisMatrix("time");

assert(isequal(size(B_OFF), [512, 2]));
assert(isequal(size(B_ON), [512, 2]));

assert(isequal(B_OFF(:,1), ...
    basisOFF_Glx.signals(1).spectrum));

assert(isequal(B_OFF_time(:,1), ...
    basisOFF_Glx.signals(1).fid));

disp('All MRSBasis validation tests passed.');