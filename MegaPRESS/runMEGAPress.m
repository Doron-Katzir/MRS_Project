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