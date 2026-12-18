classdef model
%MODEL The MP2RAGE signal model: sequence parameters, signals, contrasts and look-up tables.
%   The physics of the toolbox, as static methods:
%     atr.model.sequence      sequence parameters from BIDS sidecars or from a struct
%     atr.model.signal        closed-form signals of the two inversion images (Marques et al. 2010)
%     atr.model.contrasts     UNI, DSR and ATR of two images (complex, or magnitude with the scanner's UNI)
%     atr.model.lookup_table  the contrasts versus R1, with the monotonic branches the look-ups use
%     atr.model.apply_atr     R1 from ATR with one look-up table (the ATR1D look-up)
%   help atr.model.<name> gives the details of each.
%
%   Example
%     sequence    = atr.model.sequence('sub-01_ses-1_acq-A900_inv-1_MP2RAGE.json');
%     R1          = (0.02:0.0005:5)';
%     lookupTable = atr.model.lookup_table(atr.model.signal(sequence, R1), R1);
%
%   See also atr.lookup, atr.r1_map.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function sequence = sequence(source, options)
        %SEQUENCE Sequence parameters of an MP2RAGE (or Sa2RAGE) series, as atr.model.signal uses them.
        %   sequence = atr.model.sequence(sidecarFile)
        %   sequence = atr.model.sequence({sidecarFile1, sidecarFile2})
        %   sequence = atr.model.sequence(parameters)
        %   sequence = atr.model.sequence(..., 'PartialFourier', partialFourier)
        %
        %   Inputs
        %     sidecarFile     BIDS JSON sidecar file name of the first inversion (containing _inv-1_); the second is
        %                     found by replacing _inv-1_ with _inv-2_ (and _flip-1_ with _flip-2_ for a Sa2RAGE)
        %     {sidecarFile1, sidecarFile2}
        %                     1 x 2 cell of the BIDS JSON sidecar file names of the two inversions
        %     parameters      struct of the parameters by hand, either with the fields of the output below (TR, TI, FA,
        %                     ES, nPart) or with the BIDS names (RepetitionTimePreparation, InversionTime, FlipAngle,
        %                     RepetitionTimeExcitation, and nPart or AcquisitionMatrix with PartialFourier)
        %
        %   Options
        %     'PartialFourier'  partial-Fourier factor of the partition direction, e.g. 0.75, used when nPart is
        %                       computed from AcquisitionMatrix (default: the sidecar's PartialFourier, else 1)
        %
        %   Outputs
        %     sequence        struct of the sequence parameters:
        %       .TR           repetition time of the preparation module [s] (BIDS RepetitionTimePreparation)
        %       .TI           1 x 2, the two inversion times [s] (BIDS InversionTime of inv-1 and inv-2)
        %       .FA           1 x 2, the two nominal flip angles [deg] (BIDS FlipAngle of inv-1 and inv-2)
        %       .ES           echo spacing, the time between readout pulses [s] (BIDS RepetitionTimeExcitation)
        %       .nPart        1 x 2, readout pulses before and after the k-space centre of the partition direction
        %                     (AcquisitionMatrix(3) * [PartialFourier - 0.5, 0.5])
        %
        %   Example
        %     sequence = atr.model.sequence(struct('TR', 5, 'TI', [1.08 2.47], 'FA', [4 2], 'ES', 0.00726, ...
        %         'nPart', [48 96]));
        %
        %   See also atr.model.signal.

        arguments
            source
            options.PartialFourier double = []
        end

        % --- a struct given by hand: check and complete it ---
        if isstruct(source)
            sequence = sequence_from_struct(source, options.PartialFourier);
            check_sequence(sequence);
            return
        end

        % --- sidecar files: find the inv-2 partner if only inv-1 is given ---
        files = cellstr(source);
        if isscalar(files)
            % flip-1/2 of a Sa2RAGE, inv-1/2 of both
            files{2} = strrep(strrep(files{1}, '_inv-1_', '_inv-2_'), '_flip-1_', '_flip-2_');
            if strcmp(files{1}, files{2})
                error('atr:sequence', 'No _inv-1_ in %s: give both sidecars as a 1 x 2 cell.', files{1});
            end
        end
        sidecar1 = jsondecode(fileread(files{1}));
        sidecar2 = jsondecode(fileread(files{2}));

        % --- timing; the ms round trip matches the published maps to the last bit ---
        sequence.TR = sidecar1.RepetitionTimePreparation;
        sequence.TI = (1e3 * [sidecar1.InversionTime, sidecar2.InversionTime]) / 1e3;
        sequence.FA = [sidecar1.FlipAngle, sidecar2.FlipAngle];
        sequence.ES = (1e3 * sidecar1.RepetitionTimeExcitation) / 1e3;

        % --- readout pulses before and after the k-space centre (partition direction) ---
        partialFourier = options.PartialFourier;
        if isempty(partialFourier)
            partialFourier = partial_fourier(sidecar1);
        end
        sequence.nPart = sidecar1.AcquisitionMatrix(3) * [partialFourier - 0.5, 0.5];
        check_sequence(sequence);
        end

        function S = signal(sequence, R1, options)
        %SIGNAL Closed-form signals of the two inversion images of MP2RAGE (Marques et al. 2010).
        %   S = atr.model.signal(sequence, R1)
        %   S = atr.model.signal(sequence, R1, 'B1', B1, 'Eta', eta)
        %
        %   Inputs
        %     sequence     struct of sequence parameters from atr.model.sequence (TR, TI, FA, ES, nPart)
        %     R1           array of R1 values [1/s], any size (used as a column)
        %
        %   Options
        %     'B1'         relative B1+ that scales both flip angles: a scalar or one value per R1 (default 1)
        %     'Eta'        inversion efficiency: a scalar or one value per R1 (default 0.96); -cos(B1 pi/2) gives
        %                  the saturation of a Sa2RAGE
        %
        %   Outputs
        %     S            numel(R1) x 2, the signed signals of the first and second inversion image (M0 = 1, no T2*)
        %
        %   Example
        %     S = atr.model.signal(sequence, (0.02:0.01:5)', 'B1', 0.9, 'Eta', 0.96);
        %
        %   See also atr.model.sequence, atr.model.contrasts.

        arguments
            sequence (1, 1) struct
            R1 {mustBeNumeric}
            options.B1 {mustBeNumeric}  = 1
            options.Eta {mustBeNumeric} = 0.96
        end

        % --- inputs as columns; flip angles scaled by B1+ ---
        T1      = 1 ./ R1(:);
        eta     = options.Eta(:);
        nBefore = sequence.nPart(1);
        nAfter  = sequence.nPart(2);
        nTotal  = nBefore + nAfter;
        alpha   = options.B1(:) * sequence.FA(:)' * pi / 180;     % 1 x 2, or numel(R1) x 2

        % --- relaxation over one echo spacing and over the three gaps of the cycle ---
        E1 = exp(-sequence.ES ./ T1);
        TD = [sequence.TI(1) - nBefore * sequence.ES, sequence.TI(2) - sequence.TI(1) - nTotal * sequence.ES, ...
            sequence.TR - sequence.TI(2) - nAfter * sequence.ES];
        ETD   = exp(-TD ./ T1);                                   % numel(R1) x 3
        cosE1 = cos(alpha) .* E1;                                 % numel(R1) x 2

        % --- steady-state Mz before the inversion: through both readout trains and gaps ---
        numerator = 1 - ETD(:, 1);
        for iTrain = 1:2
            numerator = numerator .* cosE1(:, iTrain) .^ nTotal ...
                + (1 - E1) .* (1 - cosE1(:, iTrain) .^ nTotal) ./ (1 - cosE1(:, iTrain));
            numerator = numerator .* ETD(:, iTrain + 1) + (1 - ETD(:, iTrain + 1));
        end
        MzSteadyState = numerator ./ (1 + eta .* (cosE1(:, 1) .* cosE1(:, 2)) .^ nTotal .* prod(ETD, 2));

        % --- first image: inversion, recovery to the first train, pulses up to the k-space centre ---
        Mz = (-eta .* MzSteadyState .* ETD(:, 1) + (1 - ETD(:, 1))) .* cosE1(:, 1) .^ nBefore ...
            + (1 - E1) .* (1 - cosE1(:, 1) .^ nBefore) ./ (1 - cosE1(:, 1));
        S       = zeros(numel(T1), 2);
        S(:, 1) = sin(alpha(:, 1)) .* Mz;

        % --- second image: rest of the first train, the gap, then the second train up to its centre ---
        Mz = Mz .* cosE1(:, 1) .^ nAfter + (1 - E1) .* (1 - cosE1(:, 1) .^ nAfter) ./ (1 - cosE1(:, 1));
        Mz = (Mz .* ETD(:, 2) + (1 - ETD(:, 2))) .* cosE1(:, 2) .^ nBefore ...
            + (1 - E1) .* (1 - cosE1(:, 2) .^ nBefore) ./ (1 - cosE1(:, 2));
        S(:, 2) = sin(alpha(:, 2)) .* Mz;
        end

        function [uni, dsr, atrValue] = contrasts(I1, I2, options)
        %CONTRASTS UNI, DSR and ATR of the two MP2RAGE inversion images.
        %   [uni, dsr, atrValue] = atr.model.contrasts(I1, I2)
        %   [uni, dsr, atrValue] = atr.model.contrasts(I1, I2, 'ScannerUNI', scannerUni)
        %
        %   Inputs
        %     I1, I2         arrays of the first and second inversion, any size (equal sizes; usually 3-D): complex or
        %                    signed real, or the magnitudes when 'ScannerUNI' is given
        %
        %   Options
        %     'ScannerUNI'   array of the scanner's UNI image, the size of I1 (default []: compute from complex I1, I2)
        %     'UNIRange'     1 x 2, the integer range of the scanner's UNI, mapped to uni = -1/2 ... 1/2
        %                    (default [0 4095], Siemens)
        %
        %   Outputs (each the size of I1)
        %     uni            Re(conj(I1) I2) / (|I1|^2 + |I2|^2), in [-1/2, 1/2]; 0 where |I1| = |I2| = 0
        %     dsr            (|I1| - |I2|) / (2 (|I1| + |I2|)), in [-1/2, 1/2]; 0 where |I1| = |I2| = 0
        %     atrValue       the arctan-ratio contrast atan2(2 Re(conj(I1) I2), |I2|^2 - |I1|^2) / (2 pi), in (-1/2,
        %                    1/2]
        %
        %   Example
        %     [~, ~, atrValue] = atr.model.contrasts(magnitude1, magnitude2, 'ScannerUNI', scannerUni);
        %
        %   See also atr.model.lookup_table, atr.lookup.

        arguments
            I1 {mustBeNumeric}
            I2 {mustBeNumeric}
            options.ScannerUNI {mustBeNumeric} = []
            options.UNIRange (1, 2) double     = [0 4095]
        end

        % --- magnitudes and their power sum ---
        magnitude1 = abs(I1);
        magnitude2 = abs(I2);
        powerSum   = magnitude1 .^ 2 + magnitude2 .^ 2;

        % --- cross term Re(conj(I1) I2): from complex data, or from the scanner's UNI ---
        if isempty(options.ScannerUNI)
            crossTerm = real(conj(I1) .* I2);
        else
            % scanner UNI in UNIRange -> uni in [-1/2, 1/2], then back to the cross term
            uniScanner = (double(options.ScannerUNI) - options.UNIRange(1)) / diff(options.UNIRange) - 0.5;
            crossTerm  = uniScanner .* powerSum;
        end

        % --- the three contrasts ---
        uni      = crossTerm ./ powerSum;
        dsr      = (magnitude1 - magnitude2) ./ (2 * (magnitude1 + magnitude2));
        atrValue = atan2(2 * crossTerm, magnitude2 .^ 2 - magnitude1 .^ 2) / (2 * pi);

        % --- no signal: UNI and DSR are 0 instead of NaN ---
        uni(powerSum == 0) = 0;
        dsr(powerSum == 0) = 0;
        end

        function lookupTable = lookup_table(signals, R1)
        %LOOKUP_TABLE Look-up table of UNI, DSR and ATR versus R1, with the branches atr.lookup uses.
        %   lookupTable = atr.model.lookup_table(signals, R1)
        %
        %   Inputs
        %     signals          nR1 x 2, the model signals [S1 S2] on the R1 grid (from atr.model.signal)
        %     R1               nR1 x 1, the R1 grid [1/s], increasing
        %
        %   Outputs
        %     lookupTable      struct:
        %       .R1Vector      nR1 x 1, the R1 grid
        %       .UNI, .DSR     nR1 x 1, UNI and DSR on the grid
        %       .ATRVector     nR1 x 1, ATR on the grid, in (-1/2, 1/2]
        %       .ATRUnwrapped  nR1 x 1, ATR unwrapped along R1 (continuous across +-1/2)
        %       .ATRValid      nR1 x 1 logical, the monotonic ATR segment that contains R1 = 1 s^-1
        %       .ATRValidR1Range  1 x 2, the R1 range of that segment [1/s]
        %       .ATRFoldR1     R1 of the ATR turning points [1/s] (empty when ATR is monotonic on the grid)
        %       .uniU, .uniR   UNI and R1 on the monotonic UNI branch that contains R1 = 1 s^-1, sorted by UNI for
        %                      interp1
        %       .UNIbranchR1   1 x 2, the R1 range of that branch [1/s]
        %
        %   Example
        %     R1          = (0.02:0.0005:5)';
        %     lookupTable = atr.model.lookup_table(atr.model.signal(sequence, R1), R1);
        %     plot(lookupTable.R1Vector, lookupTable.ATRUnwrapped)
        %
        %   See also atr.model.signal, atr.lookup.

        arguments
            signals (:, 2) double
            R1 (:, 1) double
        end

        % --- contrasts of the model signals ---
        [lookupTable.UNI, lookupTable.DSR, lookupTable.ATRVector] = atr.model.contrasts(signals(:, 1), signals(:, 2));
        lookupTable.R1Vector = R1;

        % --- ATR is an angle: unwrap it along R1 and find where it turns (flat steps count as rising) ---
        lookupTable.ATRUnwrapped  = unwrap(2 * pi * lookupTable.ATRVector) / (2 * pi);
        direction                 = sign(diff(lookupTable.ATRUnwrapped));
        direction(direction == 0) = 1;
        turns                     = find(diff(direction) ~= 0) + 1;

        % --- keep the monotonic ATR segment that contains R1 = 1 s^-1 ---
        edges                       = [1; turns(:); numel(R1)];
        [~, iReference]             = min(abs(R1 - 1));
        segment                     = find(edges(1:end - 1) <= iReference, 1, 'last');
        lookupTable.ATRValid        = false(size(R1));
        lookupTable.ATRValid(edges(segment):edges(segment + 1)) = true;
        lookupTable.ATRValidR1Range = R1(edges(segment:segment + 1))';
        lookupTable.ATRFoldR1       = R1(turns);

        % --- UNI: the monotonic branch around R1 = 1 s^-1, between two folds ---
        slopeSign                 = sign(diff(lookupTable.UNI));
        slopeSign(slopeSign == 0) = 1;
        breaks      = [0; find(slopeSign(2:end) ~= slopeSign(1:end - 1)); numel(slopeSign)] + 1;
        branch      = find(breaks(1:end - 1) <= iReference & iReference <= breaks(2:end), 1);
        branchRange = breaks(branch):breaks(branch + 1);

        % --- the branch sorted by UNI, ready for interp1 ---
        [lookupTable.uniU, order] = sort(lookupTable.UNI(branchRange));
        lookupTable.uniR          = R1(branchRange(order));
        lookupTable.UNIbranchR1   = R1(branchRange([1 end]))';
        end

        function [R1, outOfRange] = apply_atr(atrValue, lookupTable)
        %APPLY_ATR R1 from ATR with one look-up table: circular look-up on its monotonic segment (ATR1D).
        %   [R1, outOfRange] = atr.model.apply_atr(atrValue, lookupTable)
        %
        %   ATR is an angle / 2 pi, so each value is moved into the period of the table's segment; values in the
        %   part of the circle the segment does not cover go to the nearer end (split at the middle of the gap) and
        %   are flagged. R1 is interpolated linearly. atr.lookup uses this for 'ATR1D'.
        %
        %   Inputs
        %     atrValue      array of ATR values (from atr.model.contrasts)
        %     lookupTable   struct from atr.model.lookup_table
        %
        %   Outputs
        %     R1            array of R1 [1/s], the size of atrValue (NaN where atrValue is NaN)
        %     outOfRange    logical array, true where the value lay outside the segment and was clamped
        %
        %   See also atr.model.lookup_table, atr.lookup.

        arguments
            atrValue {mustBeNumeric}
            lookupTable (1, 1) struct
        end

        % --- the monotonic segment of the table, increasing in ATR for interp1 ---
        segmentATR = lookupTable.ATRUnwrapped(lookupTable.ATRValid);
        segmentR1  = lookupTable.R1Vector(lookupTable.ATRValid);
        if segmentATR(end) < segmentATR(1)
            segmentATR = flipud(segmentATR);
            segmentR1  = flipud(segmentR1);
        end

        % --- each ATR value into the period of the segment ---
        low        = segmentATR(1);
        high       = segmentATR(end);
        atrWrapped = low + mod(double(atrValue) - low, 1);

        % --- values in the gap go to the nearer end of the segment ---
        gapMiddle  = high + (1 - (high - low)) / 2;
        atrWrapped(atrWrapped > gapMiddle) = atrWrapped(atrWrapped > gapMiddle) - 1;
        outOfRange = atrWrapped < low | atrWrapped > high;
        atrWrapped = min(max(atrWrapped, low), high);

        % --- linear interpolation; NaN stays NaN ---
        R1                  = interp1(segmentATR, segmentR1, atrWrapped, 'linear');
        R1(isnan(atrValue)) = NaN;
        end

    end
end

% --- local functions ---

function sequence = sequence_from_struct(parameters, partialFourierOverride)
% Sequence struct from the short field names or the BIDS names.
names = {'TR', 'RepetitionTimePreparation'; 'TI', 'InversionTime'; 'FA', 'FlipAngle'; ...
    'ES', 'RepetitionTimeExcitation'};
for iName = 1:size(names, 1)
    % the short name if present, else the BIDS name
    if isfield(parameters, names{iName, 1})
        sequence.(names{iName, 1}) = parameters.(names{iName, 1})(:)';
    elseif isfield(parameters, names{iName, 2})
        sequence.(names{iName, 1}) = parameters.(names{iName, 2})(:)';
    else
        error('atr:sequence', 'Missing field %s (or %s).', names{iName, 1}, names{iName, 2});
    end
end

% nPart directly, or from the matrix and the partial-Fourier factor
if isfield(parameters, 'nPart')
    sequence.nPart = parameters.nPart(:)';
elseif isfield(parameters, 'AcquisitionMatrix')
    partialFourier = partialFourierOverride;
    if isempty(partialFourier)
        partialFourier = partial_fourier(parameters);
    end
    sequence.nPart = parameters.AcquisitionMatrix(3) * [partialFourier - 0.5, 0.5];
else
    error('atr:sequence', 'Give nPart, or AcquisitionMatrix (and PartialFourier).');
end
end

function check_sequence(sequence)
% Two inversion times, two flip angles, two readout counts and scalar TR and ES.
for field = {'TI', 'FA', 'nPart'}
    if numel(sequence.(field{1})) ~= 2
        error('atr:sequence', '%s must have two values (one per inversion image), not %d.', field{1}, ...
            numel(sequence.(field{1})));
    end
end
if ~isscalar(sequence.TR) || ~isscalar(sequence.ES)
    error('atr:sequence', 'TR and ES must be scalars.');
end
end

function partialFourier = partial_fourier(sidecar)
% Partial-Fourier factor of the partition direction (1 if the sidecar has none).
partialFourier = 1;
if isfield(sidecar, 'PartialFourier')
    partialFourier = sidecar.PartialFourier;
end
% only a partition-direction factor changes the timing of the k-space centre
if isfield(sidecar, 'PartialFourierDirection') && ~strcmpi(sidecar.PartialFourierDirection, 'partition')
    partialFourier = 1;
end
end
