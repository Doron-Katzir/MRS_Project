classdef MRSBasis

    properties (SetAccess = private)

        signals
        metNames
        simulationParameters
        metadata

    end

    properties (Dependent)

        numMetabs
        numPts
        ppmAxis
        timeAxis

    end

    methods

        %% Constructor

        function obj = MRSBasis(signals, metNames, ...
                simulationParameters, options)

            arguments
                signals
                metNames string
                simulationParameters (1,1) struct
                options.metadata (1,1) struct = struct()
            end

            % Validate signal array
            assert(isa(signals, 'MRSSignal') && ...
                isvector(signals) && ~isempty(signals), ...
                'Signals must be a nonempty MRSSignal vector.');

            % Validate metabolite names
            assert(isvector(metNames) && ...
                numel(signals) == numel(metNames), ...
                'Number of signals and metabolite names must match.');

            assert(~any(ismissing(metNames)), ...
                'Metabolite names cannot be missing.');

            assert(all(strlength(strtrim(metNames)) > 0), ...
                'Metabolite names cannot be empty.');

            assert(numel(unique(metNames)) == numel(metNames), ...
                'Metabolite names must be unique.');

            % Store fundamental properties
            obj.signals = reshape(signals, 1, []);
            obj.metNames = reshape(metNames, 1, []);

            obj.simulationParameters = simulationParameters;
            obj.metadata = options.metadata;

            % Validate compatibility within basis set
            obj.validateCompatibility();

        end
        
        %% Dependent property getters

        function value = get.numMetabs(obj)
            value = numel(obj.metNames);
        end

        function value = get.numPts(obj)
            value = obj.signals(1).numPts;
        end

        function value = get.ppmAxis(obj)
            value = obj.signals(1).ppmAxis;
        end

        function value = get.timeAxis(obj)
            value = obj.signals(1).timeAxis;
        end


        %% Metabolite selection

        function newBasis = selectMetabolites(obj, names)

            arguments
                obj
                names string
            end

            assert(isvector(names) && ~isempty(names), ...
                'Provide a nonempty vector of metabolite names.');

            % Find requested metabolites
            [found, idx] = ismember(names, obj.metNames);

            assert(all(found), ...
                'One or more requested metabolites were not found.');

            % Construct subset
            newBasis = MRSBasis( ...
                obj.signals(idx), ...
                obj.metNames(idx), ...
                obj.simulationParameters, ...
                metadata = obj.metadata);

        end

        %% Basis matrix extraction

        function B = getBasisMatrix(obj, domain)

            arguments
                obj
                domain (1,1) string ...
                    {mustBeMember(domain, ["time", "frequency"])} ...
                    = "frequency"
            end

            B = complex(zeros(obj.numPts, obj.numMetabs));

            for k = 1:obj.numMetabs

                switch domain

                    case "time"
                        B(:,k) = obj.signals(k).fid;

                    case "frequency"
                        B(:,k) = obj.signals(k).spectrum;

                end

            end

        end
        
    end

    methods (Access = private)

        %% Compatibility validation

        function validateCompatibility(obj)

            ref = obj.signals(1);

            for k = 2:numel(obj.signals)

                sig = obj.signals(k);

                assert(sig.numPts == ref.numPts, ...
                    'Basis signal lengths do not match.');

                assert(sig.SW == ref.SW, ...
                    'Basis spectral bandwidths do not match.');

                assert(sig.B0 == ref.B0, ...
                    'Basis magnetic field strengths do not match.');

                assert(sig.nucleus == ref.nucleus, ...
                    'Basis nuclei do not match.');

                assert(sig.referencePPM == ref.referencePPM, ...
                    'Basis PPM references do not match.');

                assert(sig.HzPerPPM == ref.HzPerPPM, ...
                    'Basis frequency conversions do not match.');

                assert(isequaln(sig.TE, ref.TE), ...
                    'Basis echo times do not match.');

            end

        end

    end

end