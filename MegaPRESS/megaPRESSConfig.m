function cfg = megaPRESSConfig()

% Directories
cfg.workingDir = string(fileparts(mfilename('fullpath')));

cfg.filePath = fullfile(cfg.workingDir, ...
    "Data", "MPDataExportCoils.mat");

cfg.basisDir = fullfile(cfg.workingDir, ...
    "Basis_Measured");

% Acquisition and fitting settings
cfg.referencePPM = 4.7;
cfg.ppmRange = [1.5, 4.2];
cfg.noiseRange = [8, 10];

% Reference peaks
cfg.peakNamesOFF = ["NAA"; "PCr"; "GPC"];

cfg.peakRangesOFF = [
    1.85, 2.15
    2.90, 3.12
    3.12, 3.35
    ];

cfg.peakNamesON = cfg.peakNamesOFF(2:3);
cfg.peakRangesON = cfg.peakRangesOFF(2:3,:);

end