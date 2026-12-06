clear;
close all;
clc;

%% Configuration

filePath = "C:\Users\doronkatzir1\Desktop\Thesis_Lab\MRS_Project\" + ...
    "MegaPRESS\Data\MPDataExport.mat";

%% Load dataset

dataset = dataTools.loadDataset(filePath);

%% Extract measurement

%% Configuration

isMegaPRESS = true;
referencePPM = 4.7;

%% Extract measurement

measurement = dataTools.extractMeasurement(dataset, 1, ...
    isMegaPRESS = true, ...
    referencePPM = 4.7, ...
    includeWater = true);

disp(size(measurement.water.fid));

%% Validate extraction

disp(size(measurement.echoes));

if isMegaPRESS
    disp(measurement.echoInfo);
    disp(size(measurement.fidON));
    disp(size(measurement.fidOFF));
end

%% Construct MRSSignal object

sigOFF = MRSSignal( ...
    measurement.fidOFF, ...
    measurement.B0, ...
    measurement.SW, ...
    "time", ...
    referencePPM, ...
    TE = measurement.TE, ...
    nucleus = measurement.nucleus, ...
    transmitterFrequencyHz = measurement.transmitterFrequencyHz);

disp(sigOFF);

%% Construct ON signal

sigON = MRSSignal( ...
    measurement.fidON, ...
    measurement.B0, ...
    measurement.SW, ...
    "time", ...
    referencePPM, ...
    TE = measurement.TE, ...
    nucleus = measurement.nucleus, ...
    transmitterFrequencyHz = ...
        measurement.transmitterFrequencyHz);


%% Test operator overloading

sigDIFF = sigON - sigOFF;

sigSUM = sigON + sigOFF;

sigAVG = (sigON + sigOFF) / 2;

sigScaled = 2 * sigOFF;


%% Numerical validation

assert(isequal(sigDIFF.fid, sigON.fid - sigOFF.fid));

assert(isequal(sigSUM.fid, sigON.fid + sigOFF.fid));

assert(isequal(sigAVG.fid, ...
    (sigON.fid + sigOFF.fid) / 2));

assert(isequal(sigScaled.fid, 2 * sigOFF.fid));

disp('All arithmetic operations passed.');


%% Verify Fourier transform linearity

expectedDIFF = sigON.spectrum - sigOFF.spectrum;

relativeError = norm(sigDIFF.spectrum - expectedDIFF) ...
    / norm(expectedDIFF);

fprintf('Difference spectrum relative error: %.3e\n', ...
    relativeError);


%% Plot ON, OFF and DIFF

figure;

sigOFF.plot("frequency", "magnitude");
hold on;
sigON.plot("frequency", "magnitude");
sigDIFF.plot("frequency", "magnitude");

xlim([0.5, 4.5]);

legend('OFF', 'ON', 'DIFF');
title('MEGA-PRESS signal arithmetic');


%% Verify original signals preserved

assert(isequal(sigOFF.fid, measurement.fidOFF));
assert(isequal(sigON.fid, measurement.fidON));

disp('Original signals preserved.');