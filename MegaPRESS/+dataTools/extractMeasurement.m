function measurement = extractMeasurement(dataset, idx, options)

    arguments
        dataset
        idx
        options.isMegaPRESS (1,1) logical = false
        options.referencePPM (1,1) double = NaN
        options.maxRatio (1,1) double = 0.7
        options.includeWater (1,1) logical = false
        options.createSignals (1,1) logical = false
        options.setIndices double = []
    end

% Validate measurement index
validateattributes(idx, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, ...
    '<=', dataset.numMeasurements});

% Retrieve original object
img = dataset.metabProc(idx);

% Validate expected data dimensions
assert(size(img.data, 1) == 1 && ...
       size(img.data, 2) == 1 && ...
       size(img.data, 3) == 1 && ...
       size(img.data, 4) == img.numSpecPts && ...
       ndims(img.data) <= 6, ...
       'Unexpected measurement dimensions.');

% Determine number of echoes and acquisition sets
measurement.numEchoes = size(img.data, 5);
measurement.numSets = size(img.data, 6);

% Verify the sixth dimension represents acquisition sets
if measurement.numSets > 1
    assert(numel(img.dimName) >= 6 && ...
        img.dimName(6) == "Sets", ...
        'Unexpected sixth dimension.');
end

% Select acquisition sets
if isempty(options.setIndices)

    setIndices = 1:measurement.numSets;

else

    setIndices = options.setIndices;

    validateattributes(setIndices, {'numeric'}, ...
        {'vector', 'integer', '>=', 1, ...
        '<=', measurement.numSets});

    assert(numel(unique(setIndices)) == numel(setIndices), ...
        'Duplicate set indices.');

end

% Store acquisition selection
measurement.setIndices = setIndices;
measurement.numSelectedSets = numel(setIndices);

% Average selected acquisition sets
averagedData = mean(img.data(:,:,:,:,:,setIndices), 6);

% Extract all echoes
measurement.echoes = reshape(averagedData, ...
    img.numSpecPts, measurement.numEchoes);

% Extract acquisition parameters
measurement.B0 = img.B0;
measurement.SW = img.SW;
measurement.SWPPM = img.SWPPM;
measurement.nucleus = img.nucleus;
measurement.numPts = img.numSpecPts;

% Extract detailed acquisition parameters
hdr = img.metadata.hdr;

measurement.TE = hdr.MeasYaps.alTE{1} * 1e-6;
measurement.TR = hdr.MeasYaps.alTR{1} * 1e-6;

measurement.transmitterFrequencyHz = hdr.Config.Frequency;

measurement.sequence = string(hdr.Config.SequenceFileName);
measurement.protocol = string(hdr.Config.ProtocolName);

measurement.numAvgs = hdr.Config.Averages;

% Additional information
measurement.metadata = img.metadata;
measurement.idx = idx;

% Optional water reference extraction
if options.includeWater

    assert(dataset.hasWater, ...
        'Water reference requested but unavailable.');

    water = dataset.waterProc(idx);

    % Validate metabolite-water correspondence
    assert(isequal(img.metadata.file, water.metadata.file) && ...
        isequal(img.metadata.dir, water.metadata.dir), ...
        'Metabolite and water references do not match.');

    % Validate water data dimensions
    assert(numel(water.data) == water.numSpecPts && ...
        water.numEchoes == 1, ...
        'Unexpected water reference dimensions.');

    % Extract water signal
    measurement.water.fid = water.data(:);

    % Extract water acquisition parameters
    measurement.water.B0 = water.B0;
    measurement.water.SW = water.SW;
    measurement.water.SWPPM = water.SWPPM;
    measurement.water.nucleus = water.nucleus;
    measurement.water.numPts = water.numSpecPts;
    measurement.water.numAvgs = water.numAvgs;
    measurement.water.metadata = water.metadata;

end

% Optional MEGA-PRESS processing
if options.isMegaPRESS

    assert(measurement.numEchoes == 2, ...
        'MEGA-PRESS requires two echoes.');

    assert(isfinite(options.referencePPM), ...
        'A ppm reference must be provided.');

    measurement.megaFreq1 = hdr.Config.Spec_MEGA_Freq1;

    echoInfo = identifyMegaPRESSEchoes( ...
        measurement, ...
        options.referencePPM, ...
        options.maxRatio);

    measurement.echoInfo = echoInfo;

    measurement.fidON = [];
    measurement.fidOFF = [];

    if echoInfo.isIdentified

        measurement.fidON = ...
            measurement.echoes(:, echoInfo.idxON);

        measurement.fidOFF = ...
            measurement.echoes(:, echoInfo.idxOFF);

    else
        warning('Unable to identify ON and OFF reliably.');
    end

end

% Optional MRSSignal object construction
if options.createSignals

    assert(isfinite(options.referencePPM), ...
        'A ppm reference must be provided.');

    signals = cell(1, measurement.numEchoes);

    for k = 1:measurement.numEchoes

        signals{k} = MRSSignal( ...
            measurement.echoes(:,k), ...
            measurement.B0, ...
            measurement.SW, ...
            "time", ...
            options.referencePPM, ...
            TE = measurement.TE, ...
            nucleus = measurement.nucleus, ...
            transmitterFrequencyHz = ...
            measurement.transmitterFrequencyHz, ...
            metadata = measurement.metadata);

    end

    measurement.signals = [signals{:}];

    % Construct water reference signal object
    if options.includeWater

        measurement.water.signal = MRSSignal( ...
            measurement.water.fid, ...
            measurement.water.B0, ...
            measurement.water.SW, ...
            "time", ...
            options.referencePPM, ...
            nucleus = measurement.water.nucleus, ...
            metadata = measurement.water.metadata);

    end

    % Assign MEGA-PRESS signal objects
    if options.isMegaPRESS && ...
            measurement.echoInfo.isIdentified

        measurement.ON = ...
            measurement.signals(measurement.echoInfo.idxON);

        measurement.OFF = ...
            measurement.signals(measurement.echoInfo.idxOFF);

    end

end

end

function result = identifyMegaPRESSEchoes( ...
    measurement, referencePPM, maxRatio)

% Construct frequency and ppm axes
N = measurement.numPts;
SW = measurement.SW;

fHz = (-floor(N/2):ceil(N/2)-1)' * SW/N;

HzPerPPM = measurement.transmitterFrequencyHz / 1e6;
ppm = referencePPM + fHz / HzPerPPM;

% Transform both echoes
spec1 = fftshift(fft(measurement.echoes(:,1)));
spec2 = fftshift(fft(measurement.echoes(:,2)));

% Select NAA region
naaRange = [1.90, 2.15];

mask = ppm >= naaRange(1) & ...
    ppm <= naaRange(2);

assert(any(mask), 'NAA region is outside the spectrum.');

% Measure NAA peak magnitudes
P1 = max(abs(spec1(mask)));
P2 = max(abs(spec2(mask)));

peaks = [P1, P2];

% Initialize output
result.naaPeaks = peaks;
result.idxON = NaN;
result.idxOFF = NaN;
result.ratio = NaN;
result.isIdentified = false;

% Validate peak magnitudes
if any(~isfinite(peaks)) || any(peaks <= 0)
    return;
end

% Calculate suppression ratio
result.ratio = min(peaks) / max(peaks);

% Identify echoes
if result.ratio <= maxRatio && P1 ~= P2

    [~, result.idxON] = min(peaks);
    [~, result.idxOFF] = max(peaks);

    result.isIdentified = true;

end



end