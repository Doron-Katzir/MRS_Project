%% Explore real MEGA-PRESS data

clear;
clc;

S = load("MPDataExport.mat");

% Inspect the arrays
disp(size(S.metabProc))
disp(size(S.waterProc))

% Inspect the first metabolite measurement
img = S.metabProc(1);

disp(properties(img))

% Inspect spectral data and dimension labels
disp(size(img.data))
disp(img.dimName)

% Extract ON and OFF
echo1 = squeeze(img.data(:,:,:,:,1));
echo2 = squeeze(img.data(:,:,:,:,2));

disp(size(echo1))
disp(size(echo2))

disp(img.temporalAxis)

figure;

subplot(2,1,1);
plot(real(echo1));
title('Echo 1 - Raw data');

subplot(2,1,2);
plot(real(echo2));
title('Echo 2 - Raw data');

%% Transform FIDs into spectra

spec1 = fftshift(fft(echo1));
spec2 = fftshift(fft(echo2));

% Construct frequency axis in Hz
N = img.numSpecPts;
SW = img.SW;

fHz = (-floor(N/2):ceil(N/2)-1)' * SW/N;

%% Plot both spectra

figure;
plot(fHz, abs(spec1));
hold on;
plot(fHz, abs(spec2));

legend('Echo 1', 'Echo 2');
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('MEGA-PRESS spectra');
grid on;

%% Convert frequency axis to ppm

HzPerPPM = img.SW / img.SWPPM;

% Assume the carrier frequency is referenced to water
ppm = 4.7 + fHz / HzPerPPM;

figure;
plot(ppm, abs(spec1));
hold on;
plot(ppm, abs(spec2));

set(gca, 'XDir', 'reverse');
xlim([0.5, 4.5]);

legend('Echo 1', 'Echo 2');
xlabel('Frequency (ppm)');
ylabel('Magnitude');
title('MEGA-PRESS spectra');
grid on;

%% Assign MEGA-PRESS acquisition types

fidOFF = echo1;
fidON = echo2;

specOFF = spec1;
specON = spec2;

% Complex difference spectrum
specDIFF = specON - specOFF;

figure;

plot(ppm, abs(specOFF));
hold on;
plot(ppm, abs(specON));
plot(ppm, abs(specDIFF));

set(gca, 'XDir', 'reverse');
xlim([0.5, 4.5]);

legend('OFF', 'ON', 'DIFF');
xlabel('Frequency (ppm)');
ylabel('Magnitude');
grid on;