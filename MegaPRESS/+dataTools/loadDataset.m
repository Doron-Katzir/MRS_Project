function dataset = loadDataset(filePath)
% LOADDATASET Load and validate a MRS dataset.

% Validate file existence
assert(isfile(filePath), ...
    'Dataset file does not exist.');

% Load data
S = load(filePath);

% Validate required fields
assert(isfield(S, 'metabProc'), ...
    'Metabolite data is missing.');

% Organize output
dataset.metabProc = S.metabProc;

% Handle optional water reference data
dataset.hasWater = isfield(S, 'waterProc') && ...
                   ~isempty(S.waterProc);

if dataset.hasWater

    assert(numel(S.metabProc) == numel(S.waterProc), ...
        'Metabolite and water entry counts do not match.');

    dataset.waterProc = S.waterProc;

else
    dataset.waterProc = [];
end

dataset.numMeasurements = numel(S.metabProc);
dataset.filePath = string(filePath);

end