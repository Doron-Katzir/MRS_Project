function basisObj = loadBasis(filePath)
% LOADBASIS Load an LCModel basis file.

% Validate file existence
assert(isfile(filePath), ...
    'Basis file does not exist.');

% Read basis file
[B, headers, ppm, basisInfo] = VDILCM.ReadBasis(filePath);

% Extract metabolite names
basis.metNames = string({headers.metabo});

% Organize basis functions into a matrix
basis.spectra = cell2mat(cellfun(@(x) x(:), B, ...
    'UniformOutput', false));

% Store spectral axis
basis.ppm = ppm(:);

% Store additional information
basis.headers = headers;
basis.info = basisInfo;
basis.filePath = string(filePath);

% Validate dimensions
assert(size(basis.spectra, 1) == numel(basis.ppm), ...
    'Basis spectra and ppm axis dimensions do not match.');

assert(size(basis.spectra, 2) == numel(basis.metNames), ...
    'Basis spectra and metabolite counts do not match.');

%% Extract acquisition parameters

info = basis.info;

SW = 1 / info.badelt;
B0 = info.hzpppm / 42.577;
TE = info.echot * 1e-3;

N = size(basis.spectra, 1);
numMetabs = numel(basis.metNames);

idxZero = floor(N/2) + 1;
referencePPM = basis.ppm(idxZero);

%% Construct individual MRSSignal objects

signals = cell(1, numMetabs);

for k = 1:numMetabs

    % Convert spectrum to time domain
    fid = ifft(ifftshift(basis.spectra(:,k)));

    % Validate zero-padding
    fidNorm = norm(fid);
    
    if fidNorm == 0
        tailRatio = 0;
    else
        tailRatio = norm(fid(info.vectorsize+1:end)) / fidNorm;
    end

    assert(tailRatio < 1e-5, ...
        'Unexpected signal in zero-padded region.');

    % Remove zero-padding
    fid = fid(1:info.vectorsize);

    % Undo export conjugation
    fid = conj(fid);

    % Construct signal object
    signals{k} = MRSSignal( ...
        fid, B0, SW, "time", referencePPM, ...
        TE = TE, ...
        transmitterFrequencyHz = info.hzpppm * 1e6, ...
        metadata = basis.headers(k));

end

%% Store simulation parameters

simParams = struct();

simParams.B0 = B0;
simParams.SW = SW;
simParams.TE = TE;
simParams.numPts = info.vectorsize;
simParams.FWHM = info.fwhmba * info.hzpppm;
simParams.sequence = string(info.seq);

%% Store basis metadata

metadata = struct();

metadata.filePath = basis.filePath;
metadata.globalHeader = info;

%% Construct MRSBasis object

basisObj = MRSBasis( ...
    [signals{:}], ...
    basis.metNames, ...
    simParams, ...
    metadata = metadata);

end