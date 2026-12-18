classdef eta
%ETA The tissue-dependent inversion efficiency eta(R1): the line itself and its calibration.
%   atr.eta.make_line   the eta(R1) line: the calibrated default, or from anchors or coefficients
%   atr.eta.calibrate   calibrate the line from two or more MP2RAGE protocols of one subject
%   help atr.eta.<name> gives the details of each.
%
%   Example
%     etaLine = atr.eta.make_line();
%     etaLine.eta([0.3 0.7 1.1])          % CSF, GM, WM
%
%   See also atr.lookup, atr.r1_map.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function etaLine = make_line(options)
        %MAKE_LINE The effective inversion efficiency eta(R1), a straight line in R1.
        %   etaLine = atr.eta.make_line()
        %   etaLine = atr.eta.make_line('Anchors', {anchorR1, anchorEta})
        %   etaLine = atr.eta.make_line('Coefficients', [intercept slope], 'Range', R1Range)
        %
        %   Options (give Anchors or Coefficients, not both; without either: the line calibrated in the companion paper,
        %   pooled over three subjects, 3 T, adiabatic inversion, Siemens MP2RAGE)
        %     'Anchors'       1 x 2 cell {anchorR1, anchorEta}: two R1 values [1/s], increasing, and eta at them
        %     'Coefficients'  1 x 2, [intercept slope] of eta = intercept + slope R1 (slope in s)
        %     'Range'         1 x 2, increasing R1 range [1/s] of the line given by 'Coefficients' (default [0.05 2])
        %
        %   Outputs
        %     etaLine         struct, to pass to atr.lookup or atr.r1_map with 'Eta':
        %       .anchorR1     1 x 2, the R1 ends of the line [1/s]
        %       .anchorEta    1 x 2, eta at them
        %       .slope        slope [s]
        %       .intercept    eta at R1 = 0
        %       .eta          function handle: etaLine.eta(R1) gives eta for an array of R1 [1/s] (same size), linear
        %                     between the anchors and constant outside
        %
        %   Example
        %     etaLine = atr.eta.make_line('Anchors', {[0.05 2], [1.01 0.62]});
        %     etaLine.eta([0.3 0.7 1.1])          % CSF, GM, WM
        %
        %   See also atr.eta.calibrate, atr.lookup.

        arguments
            options.Anchors cell                           = {}
            options.Coefficients double                    = []
            options.Range (1, 2) double {mustBeIncreasing} = [0.05 2]
        end

        % --- one way of defining the line at a time ---
        if ~isempty(options.Anchors) && ~isempty(options.Coefficients)
            error('atr:eta', 'Give Anchors or Coefficients, not both.');
        end

        % --- calibrated default: the anchors of the pooled line of the companion paper ---
        anchorR1  = [0.05 2];
        anchorEta = [1.0103050971037744 0.616188987465633];

        % --- anchors given: two R1 values (increasing) and two eta values ---
        if ~isempty(options.Anchors)
            if numel(options.Anchors) ~= 2 || numel(options.Anchors{1}) ~= 2 || numel(options.Anchors{2}) ~= 2
                error('atr:eta', 'Anchors must be {anchorR1, anchorEta}, each with two values.');
            end
            anchorR1  = options.Anchors{1}(:)';
            anchorEta = options.Anchors{2}(:)';
            mustBeIncreasing(anchorR1);
        end

        % --- coefficients given: evaluate them at the ends of the range ---
        if ~isempty(options.Coefficients)
            if numel(options.Coefficients) ~= 2
                error('atr:eta', 'Coefficients must be [intercept slope].');
            end
            anchorR1  = options.Range;
            anchorEta = options.Coefficients(1) + options.Coefficients(2) * anchorR1;
        end

        % --- the struct: anchors, coefficients and the evaluating function ---
        etaLine.anchorR1  = anchorR1;
        etaLine.anchorEta = anchorEta;
        etaLine.slope     = diff(anchorEta) / diff(anchorR1);
        etaLine.intercept = anchorEta(1) - etaLine.slope * anchorR1(1);

        % linear between the anchors, constant outside (as interpolated in the published maps)
        etaLine.eta = @(R1) reshape(interp1(anchorR1(:), anchorEta(:), ...
            min(max(R1(:), anchorR1(1)), anchorR1(2)), 'linear'), size(R1));
        end

        function [anchors, etaLine, scan] = calibrate(series, options)
        %CALIBRATE Calibrate the eta(R1) line from two or more MP2RAGE protocols of one subject.
        %   [anchors, etaLine, scan] = atr.eta.calibrate(series)
        %   [...] = atr.eta.calibrate(series, Name, Value)
        %
        %   For CSF, GM and WM this finds the constant inversion efficiency eta at which the protocols agree best, and
        %   fits the straight line eta(R1) through these anchors, as in the companion paper. The protocols must differ
        %   in their sensitivity to eta (TI, flip angles or TR). Per series and tissue a random sample of voxels is
        %   converted to R1 with the ATR 1D look-up on a grid of constant eta (with B1+ if given); the median R1 per
        %   series is interpolated on a 0.001 eta grid, and the anchor is the eta of minimal variance of the medians
        %   across the protocols, with the mean R1 there.
        %
        %   Inputs
        %     series        struct array, one element per protocol (each in its own voxel grid; nothing is resampled):
        %       .inv1, .inv2  the inversion images: 1 x 2 cells {realFile, imagFile} of NIfTI file names, or NIfTI
        %                     file names of the magnitudes (with .uni)
        %       .uni          (optional) NIfTI file name of the scanner's UNI image, for magnitude inv1/inv2
        %       .seq          BIDS JSON sidecar file name of inv-1, or a struct (see atr.model.sequence)
        %       .GM, .WM, .CSF  NIfTI file names of the tissue probability maps (e.g. from atr.tissue.segment)
        %       .B1           (optional) NIfTI file name of the relative B1+ map in the series' grid; 0 = unknown
        %       .B1Valid      (optional) NIfTI file name of the valid-B1+ mask (valid where > 0.5; default B1 > 0)
        %       .R1           (optional) NIfTI file name of an R1 map for the CSF criterion (default: eta 0.96)
        %
        %   Options
        %     'EtaGrid'       constant eta values of the scan (default 0.70:0.025:1.00)
        %     'Threshold'     GM and WM: tissue probability above this (default 0.9)
        %     'CSFThreshold'  CSF: probability above this (default 0.95) ...
        %     'CSFMaxR1'      ... and R1 below this [1/s] (default 0.4: no partial volume with tissue)
        %     'NSample'       voxels per series and tissue (default 30000)
        %     'MinVoxels'     fewest voxels of a tissue in a series (default 100; fewer is an error)
        %     'Seed'          random seed (default 3); [] continues the current random stream
        %     'B1Grid'        B1+ values of the look-up tables (default 0.30:0.02:1.80)
        %     'R1Grid'        R1 values of the look-up tables [1/s] (default (0.02:0.0005:5)')
        %
        %   Outputs
        %     anchors       table, one row per tissue (CSF, GM, WM): tissue, R1 [1/s] and eta of the anchor, and
        %                   their range over leave-one-protocol-out folds, R1_lo, R1_hi, eta_lo, eta_hi (NaN with only
        %                   two protocols)
        %     etaLine       the line through the three anchors (struct as from atr.eta.make_line)
        %     scan          struct: .med (protocols x 3 tissues x eta, the median R1 [1/s]), .etaGrid, .tissues
        %
        %   Example
        %     series(1) = struct('inv1', {{'A_inv-1_part-real.nii.gz', 'A_inv-1_part-imag.nii.gz'}}, ...
        %         'inv2', {{'A_inv-2_part-real.nii.gz', 'A_inv-2_part-imag.nii.gz'}}, 'seq', 'A_inv-1.json', ...
        %         'GM', 'A_label-GM_probseg.nii.gz', 'WM', 'A_label-WM_probseg.nii.gz', ...
        %         'CSF', 'A_label-CSF_probseg.nii.gz', 'B1', 'A_desc-B1inMP2RAGE_TB1map.nii.gz');
        %     series(2) = ...;                          % the same for protocol B (and more)
        %     [anchors, etaLine] = atr.eta.calibrate(series);
        %
        %   See also atr.eta.make_line, atr.lookup, atr.tissue.segment.

        arguments
            series struct
            options.EtaGrid (1, :) double      = 0.70 + (0:12) * 0.025
            options.Threshold (1, 1) double    = 0.9
            options.CSFThreshold (1, 1) double = 0.95
            options.CSFMaxR1 (1, 1) double     = 0.4
            options.NSample (1, 1) double      = 30000
            options.MinVoxels (1, 1) double    = 100
            options.Seed                       = 3
            options.B1Grid (1, :) double       = 0.30 + (0:75) * 0.02
            options.R1Grid (:, 1) double       = (0.02:0.0005:5)'
        end

        % --- eta is the value that makes protocols agree: at least two are needed ---
        if numel(series) < 2
            error('atr:eta', 'Give at least two protocols: eta is the value that makes them agree.');
        end

        % --- reproducible sampling (SPM may have switched to the legacy generator) ---
        if ~isempty(options.Seed)
            rng('default');
            rng(options.Seed);
        end
        tissues    = {'CSF', 'GM', 'WM'};
        etaGrid    = options.EtaGrid;
        nProtocols = numel(series);
        medianR1   = nan(nProtocols, numel(tissues), numel(etaGrid));

        for iProtocol = 1:nProtocols
            current = series(iProtocol);

            % --- ATR contrast and sequence of the series ---
            atrContrast = series_atr(current);
            sequence    = atr.model.sequence(current.seq);

            % --- B1+ and where it is valid (without a map: B1+ = 1 everywhere) ---
            if isfield(current, 'B1') && ~isempty(current.B1)
                B1 = atr.io.read_image(current.B1);
                if isfield(current, 'B1Valid') && ~isempty(current.B1Valid)
                    B1Valid = atr.io.read_image(current.B1Valid) > 0.5;
                else
                    B1Valid = B1 > 0;
                end
                B1GridOption = {'B1Grid', options.B1Grid};
            else
                B1           = ones(size(atrContrast));
                B1Valid      = true(size(atrContrast));
                B1GridOption = {};
            end

            % --- tissue masks; CSF also needs R1 < CSFMaxR1 (free of partial volume) ---
            tissueProbability = cellfun(@(field) atr.io.read_image(current.(field)), {'GM', 'WM', 'CSF'}, ...
                'UniformOutput', false);
            csfMask           = tissueProbability{3} > options.CSFThreshold & B1Valid;
            if isfield(current, 'R1') && ~isempty(current.R1)
                csfMask = csfMask & atr.io.read_image(current.R1) < options.CSFMaxR1;
            else
                % R1 at eta 0.96 of the CSF candidates only
                candidates = find(csfMask);
                R1Csf      = atr.lookup(struct('atr', atrContrast(candidates)), sequence, 'B1', B1(candidates), ...
                    'Eta', 0.96, 'R1Grid', options.R1Grid, B1GridOption{:});
                csfMask(candidates(R1Csf >= options.CSFMaxR1)) = false;
            end
            masks = {csfMask, tissueProbability{1} > options.Threshold & B1Valid, ...
                tissueProbability{2} > options.Threshold & B1Valid};

            % --- random sample per tissue (in the order CSF, GM, WM); too few voxels is an error ---
            sampleIndex = cell(1, 3);
            for iTissue = 1:3
                tissueVoxels = find(masks{iTissue});
                if numel(tissueVoxels) < options.MinVoxels
                    error('atr:eta', 'Protocol %d has only %d %s voxels (MinVoxels %d).', iProtocol, ...
                        numel(tissueVoxels), tissues{iTissue}, options.MinVoxels);
                end
                sampleIndex{iTissue} = tissueVoxels(randperm(numel(tissueVoxels), ...
                    min(options.NSample, numel(tissueVoxels))));
            end
            selected = vertcat(sampleIndex{:});
            tissueOf = repelem(1:3, cellfun(@numel, sampleIndex))';

            % --- median R1 per tissue for every constant eta (one look-up per eta for all samples) ---
            for iEta = 1:numel(etaGrid)
                if isempty(B1GridOption)
                    R1Sample = atr.lookup(struct('atr', atrContrast(selected)), sequence, 'Eta', etaGrid(iEta), ...
                        'R1Grid', options.R1Grid);
                else
                    R1Sample = atr.lookup(struct('atr', atrContrast(selected)), sequence, 'B1', B1(selected), ...
                        'Eta', etaGrid(iEta), 'R1Grid', options.R1Grid, B1GridOption{:});
                end
                for iTissue = 1:3
                    medianR1(iProtocol, iTissue, iEta) = median(R1Sample(tissueOf == iTissue));
                end
            end
            fprintf('atr.eta.calibrate: protocol %d of %d done\n', iProtocol, nProtocols);
        end

        % --- medians interpolated onto a 0.001 grid of eta ---
        etaFine    = (min(etaGrid):0.001:max(etaGrid))';
        medianFine = zeros(nProtocols, numel(tissues), numel(etaFine));
        for iProtocol = 1:nProtocols
            for iTissue = 1:numel(tissues)
                medianFine(iProtocol, iTissue, :) = interp1(etaGrid(:), squeeze(medianR1(iProtocol, iTissue, :)), ...
                    etaFine, 'linear');
            end
        end

        % --- anchor of each tissue from all protocols, and its range when one protocol is left out ---
        [etaAnchor, R1Anchor] = deal(zeros(numel(tissues), 1));
        [etaLow, etaHigh, R1Low, R1High] = deal(nan(numel(tissues), 1));
        for iTissue = 1:numel(tissues)
            [etaAnchor(iTissue), R1Anchor(iTissue)] = min_variance_anchor(medianFine(:, iTissue, :), etaFine);

            % leave-one-out needs at least two protocols left (one protocol has zero variance at every eta)
            if nProtocols < 3
                continue
            end
            [etaLeaveOneOut, R1LeaveOneOut] = deal(zeros(nProtocols, 1));
            for iLeftOut = 1:nProtocols
                [etaLeaveOneOut(iLeftOut), R1LeaveOneOut(iLeftOut)] = min_variance_anchor( ...
                    medianFine(setdiff(1:nProtocols, iLeftOut), iTissue, :), etaFine);
            end
            etaLow(iTissue)  = min(etaLeaveOneOut);
            etaHigh(iTissue) = max(etaLeaveOneOut);
            R1Low(iTissue)   = min(R1LeaveOneOut);
            R1High(iTissue)  = max(R1LeaveOneOut);
        end
        anchors = table(string(tissues(:)), R1Anchor, etaAnchor, R1Low, R1High, etaLow, etaHigh, ...
            'VariableNames', {'tissue', 'R1', 'eta', 'R1_lo', 'R1_hi', 'eta_lo', 'eta_hi'});

        % --- the line through the three anchors, stored on the default R1 range ---
        lineCoefficients = polyfit(R1Anchor, etaAnchor, 1);
        etaLine          = atr.eta.make_line('Coefficients', [lineCoefficients(2) lineCoefficients(1)]);
        scan             = struct('med', medianR1, 'etaGrid', etaGrid, 'tissues', {tissues});
        end

    end
end

% --- local functions ---

function atrContrast = series_atr(current)
% ATR contrast of one series: complex images, or magnitudes with the scanner's UNI.
I1 = atr.io.read_image(current.inv1);
I2 = atr.io.read_image(current.inv2);
if isfield(current, 'uni') && ~isempty(current.uni)
    [~, ~, atrContrast] = atr.model.contrasts(I1, I2, 'ScannerUNI', atr.io.read_image(current.uni));
else
    [~, ~, atrContrast] = atr.model.contrasts(I1, I2);
end
end

function [etaMinimum, R1Mean] = min_variance_anchor(medianFine, etaFine)
% eta of minimal variance across the protocols, and the mean R1 there (medianFine: protocols x 1 x eta).
variances     = squeeze(var(medianFine, 0, 1));
[~, iMinimum] = min(variances);
etaMinimum    = etaFine(iMinimum);
R1Mean        = mean(medianFine(:, 1, iMinimum));
end

function mustBeIncreasing(values)
% Validator: two R1 values in increasing order.
if numel(values) ~= 2 || ~(values(2) > values(1))
    error('atr:eta', 'The two R1 values must be increasing, e.g. [0.05 2].');
end
end
