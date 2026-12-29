clear;
close all;
clc;

%% Configuration

workingDir = "C:\Users\User\Documents\Thesis_Lab\MRS_Project\" + ...
    "MegaPRESS";

basisDir = fullfile(workingDir, "Basis_Measured");

ppmRange = [1.5, 4.2];

%% Load basis functions

basisOFF = basisTools.loadBasis( ...
    fullfile(basisDir, "editOFF.basis"));

basisON = basisTools.loadBasis( ...
    fullfile(basisDir, "editON.basis"));

assert(isequal(basisOFF.metNames, basisON.metNames));

%% Inspect candidate resonance groups

BOFF = basisOFF.getBasisMatrix("frequency");
BON = basisON.getBasisMatrix("frequency");

figure;
tiledlayout(4,4);

for m = 1:basisOFF.numMetabs

    ax = nexttile;

    h1 = plot(basisOFF.ppmAxis, ...
        abs(BOFF(:,m)), 'LineWidth', 1.2);

    hold on;

    h2 = plot(basisON.ppmAxis, ...
        abs(BON(:,m)), 'LineWidth', 1.2);

    set(gca, 'XDir', 'reverse');
    xlim(ppmRange);

    title(basisOFF.metNames(m));
    grid on;

    if m == 1
        legend(ax, [h1,h2], {'OFF','ON'}, ...
            'Visible','on');
    end

end

sgtitle('Candidate resonances for parametrization');