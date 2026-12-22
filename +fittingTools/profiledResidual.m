function [r, cHat, sHat, betaHat, baselineHat, Bfit] = ...
    profiledResidual(theta, basisFids, t, mask, ...
    sFit, cFixed, betaFixed)

if nargin < 6, cFixed = []; end
if nargin < 7, betaFixed = []; end

M = size(basisFids, 2);

% Extract nonlinear parameters
gamma = theta(1:M);
delta = theta(M+1:2*M);
g = theta(2*M+1);
phi = theta(2*M+2);

% Individual Lorentzian broadening and frequency shifts
lorentzShift = exp( ...
    (-pi*t)*gamma.' + ...
    (1i*2*pi*t)*delta.');

% Shared Gaussian broadening
gaussian = exp( ...
    -((pi*g*t).^2)/(4*log(2)));

% Modify the original time-domain basis
modifiedFids = basisFids .* lorentzShift .* gaussian;

% Determine whether individual basis spectra are required
needFullBasis = isempty(cFixed) || nargout >= 6;

if needFullBasis

    Bfull = exp(1i*phi) * ...
        fftshift(fft(modifiedFids, [], 1), 1);

    Bfit = Bfull(mask, :);

else
    Bfit = [];
end

% Two fixed-shape baseline functions
K = numel(sFit);
p = linspace(-1, 1, K).';

baselineBasis = [ ...
    ones(K,1), ...
    p, ...
    1i*ones(K,1), ...
    1i*p];

if isempty(cFixed)
    % Normalize basis columns
    scales = sqrt(sum(abs(Bfit).^2, 1));

    assert(all(isfinite(scales)), ...
        "Invalid basis columns.");
    
    active = scales > 0;
    scales(~active) = 1;
    
    Bnorm = Bfit ./ scales;

    % Complex NNLS converted to a real problem

    % Stack real and imaginary components
    A = [real(Bnorm); imag(Bnorm)];
    y = [real(sFit); imag(sFit)];

    % Stack baseline components
    D = [real(baselineBasis); imag(baselineBasis)];

    % Remove components that the baseline can explain
    Aprojected = A - D * (D \ A);
    yprojected = y - D * (D \ y);

    % Estimate nonnegative metabolite amplitudes
    aHat = zeros(M, 1);
    
    aHat(active) = lsqnonneg(Aprojected(:, active), yprojected);

    % Estimate signed baseline coefficients
    betaHat = D \ (y - A*aHat);

    % Restore metabolite amplitudes
    cHat = aHat ./ scales(:);

    % Reconstruct both contributions
    metaboliteFit = Bfit * cHat;
    baselineHat = baselineBasis * betaHat;

    sHat = metaboliteFit + baselineHat;
else

    % Use supplied linear coefficients
    cHat = cFixed(:);
    betaHat = betaFixed(:);

    if needFullBasis

        metaboliteFit = Bfit * cHat;

    else

        % Combine individual metabolite FIDs before FFT
        combinedFID = modifiedFids * cHat;

        % Single FFT and global phase
        fullMetaboliteFit = exp(1i*phi) * ...
            fftshift(fft(combinedFID, [], 1), 1);

        metaboliteFit = fullMetaboliteFit(mask);

    end

    baselineHat = baselineBasis * betaHat;
    sHat = metaboliteFit + baselineHat;

end

% Normalized complex residual for lsqnonlin
difference = sFit - sHat;

r = [real(difference); imag(difference)] / norm(sFit);

end