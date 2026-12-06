clear;
close all;
clc;

%% Configuration

filePath = "C:\Users\doronkatzir1\Desktop\Thesis_Lab\MRS_Project\" + ...
    "MegaPRESS\Data\MPDataExport.mat";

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