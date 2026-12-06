%% MEGA-PRESS Monte Carlo - Steps 1-2: Noise and OFF-only fitting
% Independent from the analytical CRLB script.
% Prepare Glu/Gln basis matrices, verify OFF/DIFF noise covariance,
% and test OFF-only concentration fitting against the CRLB.

clear;
close all;
clc;

%% Configuration
basisDir = "C:\Users\User\Documents\Thesis_Lab\MRS_Project\MegaPRESS";
ppmRange = [1.8, 2.6];
sigma2 = 1;           
nSim = 5000;          % Monte Carlo repetitions
rng(1);               % Reproducible random noise

%% Load basis (PCr remains in the files for referencing)
[BONAll, headersON, ppmON, ~] = ...
    VDILCM.ReadBasis(fullfile(basisDir, "editON.basis"));
[BOFFAll, headersOFF, ppmOFF, ~] = ...
    VDILCM.ReadBasis(fullfile(basisDir, "editOFF.basis"));

metNames = string({headersON.metabo});
assert(isequal(metNames, string({headersOFF.metabo})), ...
    'ON and OFF metabolite names do not match.');
assert(isequal(ppmON(:), ppmOFF(:)), ...
    'ON and OFF ppm axes do not match.');

B_ON = cell2mat(cellfun(@(x) x(:), BONAll, 'UniformOutput', false));
B_OFF = cell2mat(cellfun(@(x) x(:), BOFFAll, 'UniformOutput', false));

idxGlu = find(metNames == "Glu");
idxGln = find(metNames == "Gln");
assert(isscalar(idxGlu) && isscalar(idxGln), ...
    'Exactly one Glu and one Gln basis are required.');

% Fit only Glu and Gln (PCr is not an unknown concentration here).
idxKeep = [idxGlu, idxGln];
metNames = metNames(idxKeep);
B_ON = B_ON(:, idxKeep);
B_OFF = B_OFF(:, idxKeep);

%% Select native frequency bins in the ppm region of interest
ppm = ppmON(:);
assert(size(B_ON,1) == numel(ppm) && isequal(size(B_ON), size(B_OFF)), ...
    'Basis dimensions do not match the ppm axis.');
roiMask = (ppm >= ppmRange(1)) & (ppm <= ppmRange(2));
nativeRows = (1:2:numel(ppm))';  % 1024-point exported basis from 512 acquired points
selectedRows = nativeRows(roiMask(nativeRows));

J_ON = B_ON(selectedRows,:);
J_OFF = B_OFF(selectedRows,:);
K = size(J_OFF,1);
assert(K > 0, 'No native frequency bins selected in this ppm range.');
fprintf('Using %d native frequency bins in %.2f-%.2f ppm.\n', ...
    K, ppmRange(1), ppmRange(2));


%% Generate simulated ON and OFF measurements

% True metabolite concentrations
cTrue = [1; 1];

% Noise-free spectra
sON = J_ON * cTrue;
sOFF = J_OFF * cTrue;

% Independent complex Gaussian noise
nON = sqrt(sigma2/2) * ...
    (randn(K,nSim) + 1i*randn(K,nSim));

nOFF = sqrt(sigma2/2) * ...
    (randn(K,nSim) + 1i*randn(K,nSim));

% Simulated noisy measurements
yON = sON + nON;
yOFF = sOFF + nOFF;

% Difference spectrum
J_DIFF = J_ON - J_OFF;
yDIFF = yON - yOFF;

%% Fit DIFF spectra

% Stack real and imaginary parts
A_DIFF = [real(J_DIFF); imag(J_DIFF)];
Y_DIFF = [real(yDIFF); imag(yDIFF)];

% Estimate concentrations for all simulations
cHat_DIFF = A_DIFF \ Y_DIFF;

% Calculate estimation statistics
meanDIFF = mean(cHat_DIFF, 2);
sdDIFF = std(cHat_DIFF, 0, 2);

% Theoretical CRLB (DIFF noise variance = 2*sigma2)
F_DIFF = statisticalTools.fisherInformation(J_DIFF, 2*sigma2);
[C_DIFF, ~] = statisticalTools.crlb(F_DIFF);

sdTheoryDIFF = sqrt(diag(C_DIFF));

% Display results
fprintf('\n===== DIFF ONLY =====\n');
disp(table( ...
    metNames(:), cTrue, meanDIFF, sdDIFF, sdTheoryDIFF, ...
    'VariableNames', ...
    {'Metabolite','True','MeanEstimate','Simulated_SD','CRLB_SD'}));

%% Fit joint ON + OFF spectra

% Concatenate basis matrices and measurements
J_JOINT = [J_ON; J_OFF];
yJOINT = [yON; yOFF];

% Stack real and imaginary parts
A_JOINT = [real(J_JOINT); imag(J_JOINT)];
Y_JOINT = [real(yJOINT); imag(yJOINT)];

% Estimate concentrations
cHat_JOINT = A_JOINT \ Y_JOINT;

% Estimation statistics
meanJOINT = mean(cHat_JOINT, 2);
sdJOINT = std(cHat_JOINT, 0, 2);

% CRLB: each measurement has variance sigma2
F_JOINT = statisticalTools.fisherInformation(J_JOINT, sigma2);
[C_JOINT, ~] = statisticalTools.crlb(F_JOINT);

sdTheoryJOINT = sqrt(diag(C_JOINT));

% Display results
fprintf('\n===== JOINT ON + OFF =====\n');
disp(table( ...
    metNames(:), cTrue, meanJOINT, sdJOINT, sdTheoryJOINT, ...
    'VariableNames', ...
    {'Metabolite','True','MeanEstimate','Simulated_SD','CRLB_SD'}));

% Compare joint to DIFF
fprintf('\n===== JOINT ON+OFF / DIFF COMPARISON =====\n');
disp(table( ...
    metNames(:), ...
    sdJOINT ./ sdDIFF, ...
    sdTheoryJOINT ./ sdTheoryDIFF, ...
    'VariableNames', ...
    {'Metabolite','Simulated_Ratio','CRLB_Ratio'}));

%% Compare concatenating and averaging two DIFF measurements

% Generate new, independent ON and OFF noise
nON2 = sqrt(sigma2/2) * ...
    (randn(K,nSim) + 1i*randn(K,nSim));

nOFF2 = sqrt(sigma2/2) * ...
    (randn(K,nSim) + 1i*randn(K,nSim));

% Construct a second DIFF measurement
yDIFF2 = J_DIFF*cTrue + (nON2 - nOFF2);

% Stack real and imaginary parts
Y_DIFF2 = [real(yDIFF2); imag(yDIFF2)];

% Method A: Concatenate the measurements

A_CONCAT = [A_DIFF; A_DIFF];
Y_CONCAT = [Y_DIFF; Y_DIFF2];

cHat_CONCAT = A_CONCAT \ Y_CONCAT;

% Method B: Average the measurements

Y_AVG = (Y_DIFF + Y_DIFF2) / 2;

cHat_AVG = A_DIFF \ Y_AVG;

% Compare results

fprintf('\nMaximum difference between estimators: %.3e\n', ...
    max(abs(cHat_CONCAT(:) - cHat_AVG(:))));

fprintf('\n===== TWO DIFFS: CONCATENATION VS AVERAGING =====\n');
disp(table( ...
    metNames(:), ...
    std(cHat_DIFF, 0, 2), ...
    std(cHat_CONCAT, 0, 2), ...
    std(cHat_AVG, 0, 2), ...
    'VariableNames', ...
    {'Metabolite', 'SingleDIFF_SD', ...
    'Concatenated_SD', 'Averaged_SD'}));

%% Fit OFF-only spectra

% Stack real and imaginary parts
A_OFF = [real(J_OFF); imag(J_OFF)];
Y_OFF = [real(yOFF); imag(yOFF)];

% Estimate concentrations
cHat_OFF = A_OFF \ Y_OFF;

% Monte Carlo statistics
meanOFF = mean(cHat_OFF, 2);
sdOFF = std(cHat_OFF, 0, 2);

% Theoretical CRLB
F_OFF = statisticalTools.fisherInformation(J_OFF, sigma2);
[C_OFF, ~] = statisticalTools.crlb(F_OFF);

sdTheoryOFF = sqrt(diag(C_OFF));

% Display results
fprintf('\n===== OFF ONLY =====\n');
disp(table( ...
    metNames(:), cTrue, meanOFF, sdOFF, sdTheoryOFF, ...
    'VariableNames', ...
    {'Metabolite','True','MeanEstimate','Simulated_SD','CRLB_SD'}));

% Compare ON+OFF against OFF alone
fprintf('\n===== JOINT ON+OFF / OFF COMPARISON =====\n');
disp(table( ...
    metNames(:), ...
    sdJOINT ./ sdOFF, ...
    sdTheoryJOINT ./ sdTheoryOFF, ...
    'VariableNames', ...
    {'Metabolite','Simulated_Ratio (Joint\OFF)','CRLB_Ratio (Joint\OFF)'}));

%% Fit OFF + DIFF (correlated noise)

% Concatenate basis matrices and measurements
J_OFF_DIFF = [J_OFF; J_DIFF];
yOFF_DIFF = [yOFF; yDIFF];

% Noise covariance matrix
I = eye(K);

Sigma_OFF_DIFF = sigma2 * [
    I, -I;
    -I, 2*I
    ];

% Whiten the correlated noise
L = chol(Sigma_OFF_DIFF, 'lower');

J_white = L \ J_OFF_DIFF;
y_white = L \ yOFF_DIFF;

% Stack real and imaginary parts
A_OFF_DIFF = [real(J_white); imag(J_white)];
Y_OFF_DIFF = [real(y_white); imag(y_white)];

% Estimate concentrations
cHat_OFF_DIFF = A_OFF_DIFF \ Y_OFF_DIFF;

% Monte Carlo statistics
meanOFF_DIFF = mean(cHat_OFF_DIFF, 2);
sdOFF_DIFF = std(cHat_OFF_DIFF, 0, 2);

% Theoretical CRLB
F_OFF_DIFF = statisticalTools.fisherInformation( ...
    J_OFF_DIFF, Sigma_OFF_DIFF);

[C_OFF_DIFF, ~] = statisticalTools.crlb(F_OFF_DIFF);

sdTheoryOFF_DIFF = sqrt(diag(C_OFF_DIFF));

% Display results
fprintf('\n===== OFF + DIFF (CORRELATED NOISE) =====\n');
disp(table( ...
    metNames(:), cTrue, meanOFF_DIFF, ...
    sdOFF_DIFF, sdTheoryOFF_DIFF, ...
    'VariableNames', ...
    {'Metabolite','True','MeanEstimate','Simulated_SD','CRLB_SD'}));

% Compare OFF+DIFF against ON+OFF
fprintf('\n===== OFF+DIFF / JOINT ON+OFF COMPARISON =====\n');
disp(table( ...
    metNames(:), ...
    sdOFF_DIFF ./ sdJOINT, ...
    sdTheoryOFF_DIFF ./ sdTheoryJOINT, ...
    'VariableNames', ...
    {'Metabolite','Simulated_Ratio','CRLB_Ratio'}));

% Compare individual concentration estimates
fprintf('\nMaximum difference between fits: %.3e\n', ...
    max(abs(cHat_OFF_DIFF(:) - cHat_JOINT(:))));

%% Compare OFF + OFF against OFF only

% Generate a second independent OFF measurement
nOFF2 = sqrt(sigma2/2) * ...
    (randn(K,nSim) + 1i*randn(K,nSim));

yOFF2 = sOFF + nOFF2;

% Concatenate two OFF measurements
J_OFF_OFF = [J_OFF; J_OFF];
yOFF_OFF = [yOFF; yOFF2];

% Stack real and imaginary parts
A_OFF_OFF = [real(J_OFF_OFF); imag(J_OFF_OFF)];
Y_OFF_OFF = [real(yOFF_OFF); imag(yOFF_OFF)];

% Fit concentrations
cHat_OFF_OFF = A_OFF_OFF \ Y_OFF_OFF;

% Simulated SD
sdOFF_OFF = std(cHat_OFF_OFF, 0, 2);

% Theoretical CRLB
F_OFF_OFF = statisticalTools.fisherInformation(J_OFF_OFF, sigma2);
[C_OFF_OFF, ~] = statisticalTools.crlb(F_OFF_OFF);

sdTheoryOFF_OFF = sqrt(diag(C_OFF_OFF));

% Display comparison
fprintf('\n===== OFF+OFF / OFF COMPARISON =====\n');

disp(table( ...
    metNames(:), ...
    sdOFF_OFF ./ sdOFF, ...
    sdTheoryOFF_OFF ./ sdTheoryOFF, ...
    'VariableNames', ...
    {'Metabolite', 'Simulated_Ratio', 'CRLB_Ratio'}));