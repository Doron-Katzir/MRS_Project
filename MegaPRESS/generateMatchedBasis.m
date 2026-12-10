%% Define spin, sequence and post-processing variables

B0 = sigOFF.B0;
TE = sigOFF.TE * 1000;

% Parameters for exporting the basis set
basisFWHM = 1;
dwellTime = sigOFF.dwellTime;
numAcqPts = sigOFF.numPts;

% Plotting parameters
FWHMHz = 5;

% Define metabolites
metabolites = [
    "Ace", "Asp", "Cr", "GABA", ...
    "Glc", "Glu", "Gln", "GSH", ...
    "GPC", "Lac", "PCr", "PCh", ...
    "Tau", "mI", "NAA", "NAAG"
];
spins = SpinsJ('B0', B0);

for m = 1:numel(metabolites)
    spins.AddMetab(metabolites(m), ...
        "concentration", 1);
end

%% Create the MEGAPRESS sequence
seqON  = Sequence.GetIdealSequence("MEGAPRESSON", "TE", TE);
seqOFF = Sequence.GetIdealSequence("MEGAPRESSOFF", "TE", TE);

%% Acquire data
[spinsOutON,  TTON]  = seqON.Apply (spins, "isVerbose", true);
[spinsOutOFF, TTOFF] = seqOFF.Apply(spins, "isVerbose", true);

TTDIFF = TTON - TTOFF;

%% Plotting the resulting spectra

N = numel(metabolites);

colors = hsv(N);
colors = rgb2hsv(colors);
colors(:,2) = 0.65;  % Saturation
colors(:,3) = 1.00;  % Brightness
colors = hsv2rgb(colors);

TTON.Plot("FWHM", FWHMHz, "B0", B0);
colororder(gca, colors);

TTOFF.Plot("FWHM", FWHMHz, "B0", B0);
colororder(gca, colors);

TTDIFF.Plot("FWHM", FWHMHz, "B0", B0);
colororder(gca, colors);

%% Create and export basis functions

outputDir = fullfile(workingDir, "Basis_Measured");

if ~isfolder(outputDir)
    mkdir(outputDir);
end

basisON = VDIBasis(TTON, ...
    "dwellTime", dwellTime, "B0", B0, "numAcqPts", numAcqPts);

basisOFF = VDIBasis(TTOFF, ...
    "dwellTime", dwellTime, "B0", B0, "numAcqPts", numAcqPts);

basisDIFF = VDIBasis(TTDIFF, ...
    "dwellTime", dwellTime, "B0", B0, "numAcqPts", numAcqPts);

basisON.ExportBasisToLCModel( ...
    fullfile(outputDir, "editON.basis"), ...
    "TE", TE, "FWHM", basisFWHM, "ampDSS", 0);

basisOFF.ExportBasisToLCModel( ...
    fullfile(outputDir, "editOFF.basis"), ...
    "TE", TE, "FWHM", basisFWHM, "ampDSS", 0);

basisDIFF.ExportBasisToLCModel( ...
    fullfile(outputDir, "editDIFF.basis"), ...
    "TE", TE, "FWHM", basisFWHM, "ampDSS", 0);

