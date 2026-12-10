function [r, cHat, sHat, betaHat, baselineHat, Bfit] = ...
    profiledResidualJoint(theta, basisFidsOFF, basisFidsON, ...
    t, mask, sOFF, sON, cFixed, betaFixed)

    if nargin < 8, cFixed = []; end
    if nargin < 9, betaFixed = []; end

    M = size(basisFidsOFF, 2);
    P = 2*M + 2;

    t = t(:);
    theta = theta(:);

    % Separate nonlinear parameters
    thetaOFF = theta(1:P);
    thetaON = theta(P+1:2*P);

    % Construct modified basis matrices
    BOFF = buildModifiedBasis(thetaOFF, basisFidsOFF, t, mask);
    BON = buildModifiedBasis(thetaON, basisFidsON, t, mask);

    % Concatenate measured spectra and basis matrices
    Bfit = [BOFF; BON];
    sFit = [sOFF(:); sON(:)];

    % Independent complex baselines
    K = numel(sOFF);
    p = linspace(-1, 1, K).';

    D = [ones(K,1), p, 1i*ones(K,1), 1i*p];

    baselineBasis = blkdiag(D, D);

    if isempty(cFixed)

        % Normalize joint basis columns
        scales = sqrt(sum(abs(Bfit).^2, 1));

        assert(all(isfinite(scales)), ...
            "Invalid basis columns.");

        active = scales > 0;
        scales(~active) = 1;

        Bnorm = Bfit ./ scales;

        % Convert complex problem to real problem
        A = [real(Bnorm); imag(Bnorm)];
        y = [real(sFit); imag(sFit)];

        Dreal = [real(baselineBasis); imag(baselineBasis)];

        % Project out baseline contributions
        Aprojected = A - Dreal * (Dreal \ A);
        yprojected = y - Dreal * (Dreal \ y);

        % Estimate shared nonnegative concentrations
        aHat = zeros(M,1);

        if any(active)
            aHat(active) = lsqnonneg( ...
                Aprojected(:,active), yprojected);
        end

        % Estimate independent baseline coefficients
        betaHat = Dreal \ (y - A*aHat);

        % Restore original basis scaling
        cHat = aHat ./ scales(:);

    else

        cHat = cFixed(:);
        betaHat = betaFixed(:);

    end

    % Reconstruct joint fitted spectrum
    baselineHat = baselineBasis * betaHat;
    sHat = Bfit * cHat + baselineHat;

    % Normalized joint complex residual
    residual = sFit - sHat;

    r = [real(residual); imag(residual)] / norm(sFit);

end


function Bfit = buildModifiedBasis(theta, basisFids, t, mask)

    M = size(basisFids, 2);

    gamma = theta(1:M);
    delta = theta(M+1:2*M);
    g = theta(2*M+1);
    phi = theta(2*M+2);

    lorentzShift = exp( ...
        (-pi*t)*gamma.' + ...
        (1i*2*pi*t)*delta.');

    gaussian = exp( ...
        -((pi*g*t).^2)/(4*log(2)));

    modifiedFids = basisFids .* lorentzShift .* gaussian;

    Bfull = exp(1i*phi) * ...
        fftshift(fft(modifiedFids, [], 1), 1);

    Bfit = Bfull(mask, :);

end