function [initialShiftHz, initialPhase, peakTable] = ...
    estimateInitialParameters(signal, basis, peakNames, peakRanges)

%% Prepare inputs

ppm = signal.ppmAxis;
spectrum = signal.spectrum;

B = basis.getBasisMatrix("frequency");

assert(basis.numPts == signal.numPts);
assert(basis.signals(1).SW == signal.SW);

peakNames = peakNames(:);
numPeaks = numel(peakNames);

[found, idxMetabs] = ismember(peakNames, basis.metNames);

assert(all(found), 'Reference metabolites not found.');
assert(isequal(size(peakRanges), [numPeaks, 2]));

%% Identify measured and simulated peaks

peakPPM = zeros(numPeaks,1);
basisPeakPPM = zeros(numPeaks,1);

for k = 1:numPeaks

    rows = find(ppm >= peakRanges(k,1) & ...
        ppm <= peakRanges(k,2));

    assert(~isempty(rows));

    [~, idx] = max(abs(spectrum(rows)));
    peakPPM(k) = ppm(rows(idx));

    [peakMagnitude, idx] = max(abs(B(rows,idxMetabs(k))));

    assert(peakMagnitude > 0, ...
        'Reference basis peak is zero.');

    basisPeakPPM(k) = ppm(rows(idx));

end

%% Estimate frequency shift

shiftHz = (peakPPM - basisPeakPPM) * signal.HzPerPPM;

initialShiftHz = median(shiftHz);

%% Shift basis functions

Btime = basis.getBasisMatrix("time");

Bshifted = Btime .* ...
    exp(1i * 2*pi * initialShiftHz * signal.timeAxis);

Bshifted = fftshift(fft(Bshifted, [], 1), 1);

%% Estimate global phase

phaseEstimates = zeros(numPeaks,1);

for k = 1:numPeaks

    mask = ppm >= peakRanges(k,1) & ...
        ppm <= peakRanges(k,2);

    b = Bshifted(mask,idxMetabs(k));
    s = spectrum(mask);

    phaseEstimates(k) = angle(b' * s);

end

initialPhase = angle(mean(exp(1i * phaseEstimates)));

%% Diagnostic table

peakTable = table( ...
    peakNames, peakPPM, basisPeakPPM, ...
    shiftHz, rad2deg(phaseEstimates), ...
    'VariableNames', ...
    {'Metabolite', 'Measured_ppm', 'Basis_ppm', ...
    'Shift_Hz', 'Phase_deg'});

end