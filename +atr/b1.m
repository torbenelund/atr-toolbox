classdef b1
%B1 Relative B1+ maps: from a Sa2RAGE acquisition, and resampled onto an MP2RAGE series.
%   atr.b1.sa2rage     relative B1+ map from the two Sa2RAGE images (closed-form signal model)
%   atr.b1.to_target   rigid SPM coregistration of a B1+ map to an MP2RAGE series, and sampling on its grid
%   help atr.b1.<name> gives the details of each.
%
%   Example
%     sequence = atr.model.sequence('sub-01_ses-1_flip-1_inv-1_TB1SRGE.json');
%     B1Map    = atr.b1.sa2rage(I1, I2, sequence);
%
%   See also atr.lookup, atr.run_bids.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function [B1Map, head, curve] = sa2rage(I1, I2, sequence, options)
        %SA2RAGE Relative B1+ map from a Sa2RAGE acquisition (MP2RAGE sequence with saturation, not inversion).
        %   [B1Map, head, curve] = atr.b1.sa2rage(I1, I2, sequence)
        %   [B1Map, head, curve] = atr.b1.sa2rage(I1, I2, sequence, Name, Value)
        %
        %   The data are matched to a curve from the closed-form signal model: saturation efficiency -cos(B1+ pi/2),
        %   flip angles scaled by B1+, T1 = 1 s (the curve depends little on T1); the monotonic part around B1+ = 1 is
        %   used.
        %
        %   Inputs
        %     I1, I2         3-D arrays of the two Sa2RAGE images (equal sizes): complex or signed real, or the
        %                    magnitudes when 'ScannerUNI' is given
        %     sequence       struct of sequence parameters of the Sa2RAGE from atr.model.sequence
        %
        %   Options
        %     'Curve'        quantity matched to the model: 'uni' (default) UNI = Re(conj(I1) I2) / (|I1|^2 + |I2|^2),
        %                    which the scanner also writes; 'ratio' Re(I1)/Re(I2), as in Marques' earlier scripts (needs
        %                    complex or signed images, not 'ScannerUNI')
        %     'ScannerUNI'   3-D array of the scanner's UNI image (see atr.model.contrasts); default []
        %     'T1'           T1 of the curve [s] (default 1)
        %     'B1Grid'       column of B1+ values of the curve (default (0.005:0.005:2.5)')
        %
        %   Outputs
        %     B1Map          3-D array, the size of I1: relative B1+ (1 = nominal), 0 outside the head
        %     head           3-D logical array: the head mask (atr.tissue.head_mask of I1, I2)
        %     curve          struct of the curve used: .B1 and .curve (sorted by the curve value), .curveType,
        %                    .T1average and .B1range (1 x 2, the B1+ range of the monotonic part)
        %
        %   Example
        %     B1Map = atr.b1.sa2rage(I1, I2, atr.model.sequence('sub-01_ses-1_flip-1_inv-1_TB1SRGE.json'));
        %
        %   See also atr.b1.to_target, atr.model.signal.

        arguments
            I1 {mustBeNumeric}
            I2 {mustBeNumeric}
            sequence (1, 1) struct
            options.Curve (1, :) char {mustBeMember(options.Curve, {'uni', 'ratio'})} = 'uni'
            options.ScannerUNI {mustBeNumeric}                                       = []
            options.T1 (1, 1) double                                                 = 1
            options.B1Grid (:, 1) double                                             = (0.005:0.005:2.5)'
        end

        % --- the ratio curve needs the signed images, which a scanner UNI does not give ---
        useRatio = strcmp(options.Curve, 'ratio');
        if useRatio && ~isempty(options.ScannerUNI)
            error('atr:b1', 'Curve ''ratio'' needs complex (or signed) images, not ScannerUNI.');
        end

        % --- model signals on the B1+ grid: saturation (eta = -cos(B1 pi/2)) and scaled flip angles ---
        B1Grid  = options.B1Grid;
        signals = atr.model.signal(sequence, ones(size(B1Grid)) / options.T1, 'B1', B1Grid, ...
            'Eta', -cos(B1Grid * pi / 2));
        if useRatio
            modelCurve = real(signals(:, 1)) ./ real(signals(:, 2));
        else
            modelCurve = atr.model.contrasts(signals(:, 1), signals(:, 2));
        end

        % --- monotonic part of the curve around B1+ = 1 (flat steps take the first direction) ---
        slopeSign                 = sign(diff(modelCurve));
        slopeSign(slopeSign == 0) = slopeSign(find(slopeSign, 1));
        breaks                    = [0; find(slopeSign(2:end) ~= slopeSign(1:end - 1)); numel(slopeSign)] + 1;
        [~, iReference]           = min(abs(B1Grid - 1));
        segment                   = find(breaks(1:end - 1) <= iReference & iReference <= breaks(2:end), 1);
        segmentRange              = breaks(segment):breaks(segment + 1);

        % --- sorted by the curve value, ready for interp1 ---
        [curveSorted, order] = sort(modelCurve(segmentRange));
        B1Sorted             = B1Grid(segmentRange(order));
        curve                = struct('B1', B1Sorted, 'curve', curveSorted, 'curveType', options.Curve, ...
            'T1average', options.T1, 'B1range', [B1Sorted(1) B1Sorted(end)]);

        % --- the same quantity of the data: UNI (complex or scanner UNI), or Re(I1)/Re(I2) ---
        if useRatio
            dataValue = real(I1) ./ real(I2);
        else
            dataValue = atr.model.contrasts(I1, I2, 'ScannerUNI', options.ScannerUNI);
        end
        head = atr.tissue.head_mask(I1, I2);

        % --- B1+ by linear interpolation, clamped to the curve; zero outside the head ---
        B1Map        = interp1(curveSorted, B1Sorted, min(max(dataValue, curveSorted(1)), curveSorted(end)), ...
            'linear');
        B1Map(~head) = 0;
        end

        function [B1Map, valid, coregistration] = to_target(targetMagnitude, B1Source, options)
        %TO_TARGET Resample a B1+ map onto the grid of an MP2RAGE series after rigid coregistration (SPM).
        %   [B1Map, valid, coregistration] = atr.b1.to_target(targetMagnitude, B1Source)
        %   [...] = atr.b1.to_target(..., Name, Value)
        %
        %   The magnitude image of the B1+ acquisition is registered rigidly to the magnitude image of the series with
        %   SPM's normalised mutual information, and the B1+ map and its head mask are sampled trilinearly on the
        %   series' grid. SPM reads no .nii.gz, so all four files must be uncompressed.
        %
        %   Inputs
        %     targetMagnitude  NIfTI file name (.nii) of the series' magnitude image, e.g. its |INV2|: the target grid
        %     B1Source         struct of NIfTI file names (.nii) of the B1+ acquisition, all in one grid:
        %       .magnitude     its magnitude image, e.g. the Sa2RAGE |INV2| (registered to targetMagnitude)
        %       .B1            the B1+ map
        %       .head          its head mask
        %
        %   Options
        %     'Sep'        sampling distances of spm_coreg [mm] (default [8 4 2])
        %     'Tol'        1 x 6, tolerances of the six rigid parameters (default [0.01 0.01 0.01 0.001 0.001 0.001])
        %     'Threshold'  minimum resampled head mask of a valid voxel (default 0.99)
        %
        %   Outputs
        %     B1Map            3-D array in the target grid: the resampled B1+ map (not masked)
        %     valid            3-D logical array in the target grid: resampled head mask > 'Threshold' and B1+ > 0
        %     coregistration   struct: .coregParamsSpmMatrix (1 x 6 rigid parameters, translations mm, rotations rad,
        %                      as spm_matrix), .cost ('nmi'), .sep, .tol
        %
        %   Example
        %     B1Source       = struct('magnitude', 'sa2rage_inv2.nii', 'B1', 'sa2rage_B1.nii', ...
        %         'head', 'sa2rage_head.nii');
        %     [B1Map, valid] = atr.b1.to_target('inv2.nii', B1Source);
        %
        %   See also atr.b1.sa2rage, atr.lookup.

        arguments
            targetMagnitude (1, :) char
            B1Source (1, 1) struct {mustHaveFiles(B1Source)}
            options.Sep (1, :) double       = [8 4 2]
            options.Tol (1, 6) double       = [0.01 0.01 0.01 0.001 0.001 0.001]
            options.Threshold (1, 1) double = 0.99
        end

        % --- SPM must be on the path ---
        if exist('spm_coreg', 'file') ~= 2
            error('atr:spm', 'SPM is needed: run atr_setup(''SPM'', folder) first.');
        end

        % --- rigid registration of the B1+ magnitude to the series' magnitude ---
        targetVolume    = spm_vol(targetMagnitude);
        B1Volume        = spm_vol(B1Source.magnitude);
        rigidParameters = spm_coreg(targetVolume, B1Volume, struct('cost_fun', 'nmi', 'sep', options.Sep, ...
            'tol', options.Tol));

        % --- voxel coordinates of every target voxel in the B1+ image ---
        targetToB1  = B1Volume.mat \ spm_matrix(rigidParameters(:)') * targetVolume.mat;
        [i, j, k]   = ndgrid(1:targetVolume.dim(1), 1:targetVolume.dim(2), 1:targetVolume.dim(3));
        coordinates = targetToB1 * [i(:) j(:) k(:) ones(numel(i), 1)]';
        clear i j k

        % --- trilinear sampling of B1+ and of its head mask ---
        B1Map       = spm_sample_vol(spm_vol(B1Source.B1), coordinates(1, :), coordinates(2, :), coordinates(3, :), 1);
        headSampled = spm_sample_vol(spm_vol(B1Source.head), coordinates(1, :), coordinates(2, :), ...
            coordinates(3, :), 1);

        % --- valid where the B1+ head mask covers the voxel almost fully ---
        valid          = reshape(headSampled(:) > options.Threshold & B1Map(:) > 0, targetVolume.dim);
        B1Map          = reshape(B1Map, targetVolume.dim);
        coregistration = struct('coregParamsSpmMatrix', rigidParameters(:)', 'cost', 'nmi', ...
            'sep', options.Sep, 'tol', options.Tol);
        end

    end
end

% --- local functions ---

function mustHaveFiles(B1Source)
% Validator of to_target: B1Source names an existing magnitude image, B1+ map and head mask.
for field = {'magnitude', 'B1', 'head'}
    if ~isfield(B1Source, field{1}) || ~isfile(B1Source.(field{1}))
        error('atr:b1:to_target', 'B1Source.%s must name an existing .nii file.', field{1});
    end
end
end
