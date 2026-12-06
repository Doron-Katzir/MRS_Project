classdef MRSSignal

    properties (SetAccess = private)

        fid
        B0
        SW
        referencePPM
        TE
        nucleus
        transmitterFrequencyHz
        metadata

    end

    properties (Dependent)

        numPts
        dwellTime
        timeAxis
        freqAxis
        HzPerPPM
        ppmAxis
        spectrum

    end

    methods

        % Constructor
        function obj = MRSSignal(data, B0, SW, ...
                domain, referencePPM, options)

            arguments
                data {mustBeNumeric, mustBeVector, ...
                    mustBeNonempty, mustBeFinite}

                B0 (1,1) double {mustBeReal, ...
                    mustBeFinite, mustBePositive}

                SW (1,1) double {mustBeReal, ...
                    mustBeFinite, mustBePositive}

                domain (1,1) string ...
                    {mustBeMember(domain, ["time", "frequency"])}

                referencePPM (1,1) double ...
                    {mustBeReal, mustBeFinite}

                options.TE (1,1) double {mustBeReal} = NaN
                options.nucleus (1,1) string = "1H"

                options.transmitterFrequencyHz (1,1) double ...
                    {mustBeReal} = NaN

                options.metadata (1,1) struct = struct()
            end

            % Validate optional acquisition parameters
            assert(isnan(options.TE) || ...
                (isfinite(options.TE) && options.TE >= 0), ...
                'Invalid echo time.');

            assert(isnan(options.transmitterFrequencyHz) || ...
                (isfinite(options.transmitterFrequencyHz) && ...
                options.transmitterFrequencyHz > 0), ...
                'Invalid transmitter frequency.');

            % Ensure column vector representation
            data = double(data(:));

            % Convert input to time domain
            switch domain

                case "time"
                    obj.fid = data;

                case "frequency"
                    obj.fid = ifft(ifftshift(data));

            end

            % Store acquisition parameters
            obj.B0 = B0;
            obj.SW = SW;
            obj.referencePPM = referencePPM;

            obj.TE = options.TE;
            obj.nucleus = upper(options.nucleus);

            obj.transmitterFrequencyHz = ...
                options.transmitterFrequencyHz;

            obj.metadata = options.metadata;

        end

        %% Dependent property getters

        function value = get.numPts(obj)
            value = numel(obj.fid);
        end

        function value = get.dwellTime(obj)
            value = 1 / obj.SW;
        end

        function value = get.timeAxis(obj)
            value = (0:obj.numPts-1)' * obj.dwellTime;
        end

        function value = get.freqAxis(obj)
            N = obj.numPts;

            value = (-floor(N/2):ceil(N/2)-1)' ...
                * obj.SW / N;
        end

        function value = get.HzPerPPM(obj)

            if isfinite(obj.transmitterFrequencyHz)

                value = obj.transmitterFrequencyHz / 1e6;

            else

                assert(obj.nucleus == "1H", ...
                    'Transmitter frequency required for non-proton signals.');

                value = 42.577 * obj.B0;

            end

        end

        function value = get.ppmAxis(obj)
            value = obj.referencePPM + ...
                obj.freqAxis / obj.HzPerPPM;
        end

        function value = get.spectrum(obj)
            value = fftshift(fft(obj.fid));
        end

        %% Signal modification methods

        function obj = frequencyShift(obj, deltaHz)

            arguments
                obj
                deltaHz (1,1) double {mustBeReal, mustBeFinite}
            end

            obj.fid = obj.fid .* ...
                exp(1i * 2 * pi * deltaHz * obj.timeAxis);

        end

        function obj = phaseShift(obj, phi)

            arguments
                obj
                phi (1,1) double {mustBeReal, mustBeFinite}
            end

            obj.fid = obj.fid .* exp(1i * phi);

        end

        function obj = lorentzianBroaden(obj, gamma)

            arguments
                obj
                gamma (1,1) double {mustBeReal, ...
                    mustBeFinite, mustBeNonnegative}
            end

            obj.fid = obj.fid .* ...
                exp(-pi * gamma * obj.timeAxis);

        end

        function obj = gaussianBroaden(obj, g)

            arguments
                obj
                g (1,1) double {mustBeReal, ...
                    mustBeFinite, mustBeNonnegative}
            end

            obj.fid = obj.fid .* ...
                exp(-(pi * g * obj.timeAxis).^2 / (4 * log(2)));

        end

        function obj = scale(obj, alpha)

            arguments
                obj
                alpha (1,1) double {mustBeReal, mustBeFinite}
            end

            obj.fid = alpha * obj.fid;

        end

        function obj = zeroFill(obj, N)

            arguments
                obj
                N (1,1) double {mustBeInteger, ...
                    mustBeFinite, mustBePositive}
            end

            assert(N >= obj.numPts, ...
                'Target length cannot be smaller than current length.');

            obj.fid = [obj.fid; zeros(N - obj.numPts, 1)];

        end

        function obj = truncate(obj, N)

            arguments
                obj
                N (1,1) double {mustBeInteger, ...
                    mustBeFinite, mustBePositive}
            end

            assert(N <= obj.numPts, ...
                'Target length cannot exceed current length.');

            obj.fid = obj.fid(1:N);

        end

        function obj = resample(obj, newSW)

            arguments
                obj
                newSW (1,1) double {mustBeReal, ...
                    mustBeFinite, mustBePositive}
            end

            if newSW == obj.SW
                return;
            end

            % Calculate rational resampling factors
            [p, q] = rat(newSW / obj.SW, 1e-10);

            % Resample the FID
            obj.fid = resample(obj.fid, p, q);

            % Update spectral bandwidth
            obj.SW = obj.SW * p / q;

        end
        
        %% Signal examination methods

        function [s, ppm, mask] = getROI(obj, ppmRange)
        
            arguments
                obj
                ppmRange (1,2) double {mustBeReal, mustBeFinite}
            end
        
            assert(ppmRange(1) < ppmRange(2), ...
                'Invalid ppm range.');
        
            ppm = obj.ppmAxis;
            s = obj.spectrum;
        
            mask = ppm >= ppmRange(1) & ...
                   ppm <= ppmRange(2);
        
            assert(any(mask), ...
                'No spectral points within requested range.');
        
            s = s(mask);
            ppm = ppm(mask);
        
        end
        
        
        function [noiseVar, noiseSD] = estimateNoise(obj, domain, region)
        
            arguments
                obj
                domain (1,1) string ...
                    {mustBeMember(domain, ["time", "frequency"])}
                region (1,2) double {mustBeReal, mustBeFinite}
            end
        
            assert(region(1) < region(2), ...
                'Invalid noise estimation region.');
        
            % Extract noise samples
            switch domain
        
                case "time"
        
                    t = obj.timeAxis;
        
                    mask = t >= region(1) & ...
                           t <= region(2);
        
                    noiseSamples = obj.fid(mask);
        
                case "frequency"
        
                    noiseSamples = obj.getROI(region);
        
            end
        
            assert(numel(noiseSamples) >= 2, ...
                'Insufficient samples for noise estimation.');
        
            % Complex noise variance and standard deviation
            noiseVar = var(noiseSamples);
            noiseSD = sqrt(noiseVar);
        
        end
        
        
        function [peakMag, peakPPM, peakValue] = getPeak(obj, ppmRange)
        
            arguments
                obj
                ppmRange (1,2) double {mustBeReal, mustBeFinite}
            end
        
            % Extract spectral region
            [s, ppm] = obj.getROI(ppmRange);
        
            % Locate maximum magnitude
            [peakMag, idx] = max(abs(s));
        
            peakPPM = ppm(idx);
            peakValue = s(idx);
        
        end
        
        
        function [snrLinear, snrDB] = getSNR(obj, peakRange, noiseRange)
        
            arguments
                obj
                peakRange (1,2) double {mustBeReal, mustBeFinite}
                noiseRange (1,2) double {mustBeReal, mustBeFinite}
            end
        
            % Estimate peak magnitude
            peakMag = obj.getPeak(peakRange);
        
            % Estimate frequency-domain noise
            [~, noiseSD] = obj.estimateNoise( ...
                "frequency", noiseRange);
        
            assert(noiseSD > 0, ...
                'Estimated noise standard deviation is zero.');
        
            % Calculate SNR
            snrLinear = peakMag / noiseSD;
        
            snrDB = 20 * log10(snrLinear);
        
        end
        
        
        function h = plot(obj, domain, component)
        
            arguments
                obj
                domain (1,1) string ...
                    {mustBeMember(domain, ["time", "frequency"])} ...
                    = "frequency"
        
                component (1,1) string ...
                    {mustBeMember(component, ...
                    ["real", "imaginary", "magnitude", "phase"])} ...
                    = "magnitude"
            end
        
            % Select signal and axis
            switch domain
        
                case "time"
                    x = obj.timeAxis;
                    y = obj.fid;
                    xLabelText = 'Time (s)';
        
                case "frequency"
                    x = obj.ppmAxis;
                    y = obj.spectrum;
                    xLabelText = 'Chemical shift (ppm)';
        
            end
        
            % Select signal component
            switch component
        
                case "real"
                    y = real(y);
        
                case "imaginary"
                    y = imag(y);
        
                case "magnitude"
                    y = abs(y);
        
                case "phase"
                    y = angle(y);
        
            end
        
            % Plot
            h = plot(x, y);
        
            xlabel(xLabelText);
        
            if component == "phase"
                ylabel('Phase (rad)');
            else
                ylabel(component + " amplitude");
            end
        
            title(domain + " domain - " + component);
        
            if domain == "frequency"
                set(gca, 'XDir', 'reverse');
            else
                set(gca, 'XDir', 'normal');
            end
        
            grid on;
        
        end

        %% Operator overloading

        function obj = plus(obj, other)

            obj.validateCompatibility(other);

            obj.fid = obj.fid + other.fid;

        end


        function obj = minus(obj, other)

            obj.validateCompatibility(other);

            obj.fid = obj.fid - other.fid;

        end


        function obj = mtimes(a, b)

            if isa(a, 'MRSSignal') && isnumeric(b)

                obj = a.scale(b);

            elseif isnumeric(a) && isa(b, 'MRSSignal')

                obj = b.scale(a);

            else

                error('Multiplication requires a signal and a scalar.');

            end

        end


        function obj = mrdivide(obj, alpha)

            validateattributes(alpha, {'numeric'}, ...
                {'scalar', 'real', 'finite', 'nonzero'});

            obj = obj.scale(1 / alpha);

        end

    end

    methods (Access = private)

        function validateCompatibility(obj, other)

            assert(isa(other, 'MRSSignal'), ...
                'Both inputs must be MRSSignal objects.');

            assert(isscalar(obj) && isscalar(other), ...
                'Operations require individual signal objects.');

            assert(obj.numPts == other.numPts, ...
                'Signal lengths do not match.');

            assert(obj.SW == other.SW, ...
                'Spectral bandwidths do not match.');

            assert(obj.nucleus == other.nucleus, ...
                'Nuclei do not match.');

            assert(obj.referencePPM == other.referencePPM, ...
                'PPM references do not match.');

            assert(obj.HzPerPPM == other.HzPerPPM, ...
                'Frequency conversions do not match.');

        end

    end
    
end