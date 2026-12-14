function [anchors, etaLine, scan] = calibrate_eta(series, options)
%CALIBRATE_ETA Calibrate the eta(R1) line from two or more MP2RAGE protocols of one subject.
%   [anchors, etaLine] = atr.calibrate_eta(series) finds, for CSF, GM and WM, the constant inversion efficiency eta at
%   which the protocols agree best, and fits the straight line eta(R1) through these anchors, as in the companion
%   paper. The protocols must differ in their sensitivity to eta (other TI, flip angles or TR): eta is then the
%   value that makes their R1 agree.
%
%   For every series and tissue a random sample of voxels is converted to R1 with the ATR 1D look-up on a grid of
%   constant eta values (with the B1+ map if given); the median R1 per series is interpolated on a 0.001 eta grid,
%   and the anchor is the eta of minimal variance of the medians across the protocols, with the mean R1 there.
%
%   series is a struct array, one element per protocol (each in its own grid; nothing is resampled), with fields
%     inv1, inv2   the two inversion images: {real, imag} NIfTI pairs, or magnitude files with the field uni
%     uni          (optional) scanner UNI image file, for magnitude inv1/inv2
%     seq          sequence parameters: inv-1 sidecar file or struct (see atr.sequence)
%     GM, WM, CSF  tissue probability maps (e.g. from atr.segment_r1 of the series' R1 map)
%     B1           (optional) relative B1+ in the series' grid (e.g. desc-B1inMP2RAGE_TB1map); 0 = unknown
%     B1Valid      (optional) voxels with a valid B1+ (default: B1 > 0)
%     R1           (optional) R1 map for the CSF criterion R1 < 'CSFMaxR1' (default: computed with eta 0.96)
%
%   Options
%     'EtaGrid'       constant eta values of the scan (default 0.70:0.025:1.00)
%     'Threshold'     GM and WM: probability above this (default 0.9)
%     'CSFThreshold'  CSF: probability above this (default 0.95) ...
%     'CSFMaxR1'      ... and R1 below this [1/s] (default 0.4: no partial volume with tissue)
%     'NSample'       voxels per series and tissue (default 30000)
%     'Seed'          random seed (default 3); [] continues the current random stream
%     'B1Grid'        B1+ grid of the look-up tables (default 0.30:0.02:1.80)
%     'R1Grid'        R1 grid of the look-up tables (default (0.02:0.0005:5)')
%
%   Outputs
%     anchors  table with tissue, R1, eta and their range over leave-one-protocol-out folds (R1_lo ... eta_hi)
%     etaLine  the line through the anchors (atr.eta_line), to pass to atr.lookup or atr.r1_map with 'Eta'
%     scan     the medians per protocol, tissue and eta (scan.med), and the eta grid (scan.etaGrid)
%
%   Example
%     s(1) = struct('inv1', {{'A_inv-1_part-real.nii.gz', 'A_inv-1_part-imag.nii.gz'}}, ...
%                   'inv2', {{'A_inv-2_part-real.nii.gz', 'A_inv-2_part-imag.nii.gz'}}, 'seq', 'A_inv-1.json', ...
%                   'GM', 'A_label-GM_probseg.nii.gz', 'WM', 'A_label-WM_probseg.nii.gz', ...
%                   'CSF', 'A_label-CSF_probseg.nii.gz', 'B1', 'A_desc-B1inMP2RAGE_TB1map.nii.gz');
%     s(2) = ...;                               % the same for protocol B (and more)
%     [anchors, etaLine] = atr.calibrate_eta(series);
%     atr.r1_map(..., 'Eta', etaLine);
%
%   See also atr.eta_line, atr.lookup, atr.segment_r1.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    series struct
    options.EtaGrid (1, :) double      = 0.70 + (0:12) * 0.025
    options.Threshold (1, 1) double    = 0.9
    options.CSFThreshold (1, 1) double = 0.95
    options.CSFMaxR1 (1, 1) double     = 0.4
    options.NSample (1, 1) double      = 30000
    options.Seed                       = 3
    options.B1Grid (1, :) double = 0.30 + (0:75) * 0.02
    options.R1Grid (:, 1) double = (0.02:0.0005:5)'
end
if numel(series) < 2
    error('atr:calibrate_eta', 'Give at least two protocols: eta is the value that makes them agree.');
end
if ~isempty(options.Seed)
    rng('default');                              % SPM may have switched to the legacy generator
    rng(options.Seed);
end
tissues    = {'CSF', 'GM', 'WM'};
etaGrid    = options.EtaGrid;
nProtocols = numel(series);
medianR1   = nan(nProtocols, numel(tissues), numel(etaGrid));

for iProtocol = 1:nProtocols
    current = series(iProtocol);
    % --- ATR contrast of the series ---
    I1 = atr.read_image(current.inv1);
    I2 = atr.read_image(current.inv2);
    if isfield(current, 'uni') && ~isempty(current.uni)
        [~, ~, atrContrast] = atr.contrasts(I1, I2, 'ScannerUNI', atr.read_image(current.uni));
    else
        [~, ~, atrContrast] = atr.contrasts(I1, I2);
    end
    clear I1 I2
    sequence = atr.sequence(current.seq);

    % --- B1+ and where it is valid (without a map: B1+ = 1 everywhere) ---
    if isfield(current, 'B1') && ~isempty(current.B1)
        B1 = atr.read_image(current.B1);
        if isfield(current, 'B1Valid') && ~isempty(current.B1Valid)
            B1Valid = atr.read_image(current.B1Valid) > 0.5;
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
    tissueProbability = cellfun(@(field) atr.read_image(current.(field)), {'GM', 'WM', 'CSF'}, 'UniformOutput', false);
    csf               = tissueProbability{3} > options.CSFThreshold & B1Valid;
    if isfield(current, 'R1') && ~isempty(current.R1)
        R1map = atr.read_image(current.R1);
        csf   = csf & R1map < options.CSFMaxR1;
    else
        % R1 at eta 0.96 of the CSF candidates only
        index        = find(csf);
        lookupResult = atr.lookup(struct('atr', atrContrast(index)), sequence, 'B1', B1(index), 'Eta', 0.96, ...
            'R1Grid', options.R1Grid, B1GridOption{:});
        csf(index(lookupResult >= options.CSFMaxR1)) = false;
    end
    masks = {csf, tissueProbability{1} > options.Threshold & B1Valid, ...
        tissueProbability{2} > options.Threshold & B1Valid};

    % --- random sample per tissue (in the order CSF, GM, WM) ---
    index = cell(1, 3);
    for iTissue = 1:3
        tissueVoxels   = find(masks{iTissue});
        index{iTissue} = tissueVoxels(randperm(numel(tissueVoxels), min(options.NSample, numel(tissueVoxels))));
    end
    selected = vertcat(index{:});
    tissueOf = repelem(1:3, cellfun(@numel, index))';

    % --- median R1 per tissue for every constant eta (one look-up per eta for all samples) ---
    for iEta = 1:numel(etaGrid)
        if isempty(B1GridOption)
            lookupResult = atr.lookup(struct('atr', atrContrast(selected)), sequence, 'Eta', etaGrid(iEta), ...
                'R1Grid', options.R1Grid);
        else
            lookupResult = atr.lookup(struct('atr', atrContrast(selected)), sequence, 'B1', B1(selected), 'Eta', ...
                etaGrid(iEta), 'R1Grid', options.R1Grid, ...
                B1GridOption{:});
        end
        for iTissue = 1:3
            medianR1(iProtocol, iTissue, iEta) = median(lookupResult(tissueOf == iTissue));
        end
    end
    fprintf('calibrate_eta: protocol %d of %d done\n', iProtocol, nProtocols);
end

% --- anchors: eta of minimal cross-protocol variance (0.001 grid), with leave-one-protocol-out ranges ---
% medians interpolated onto a 0.001 grid of eta
etaFine    = (min(etaGrid):0.001:max(etaGrid))';
medianFine = zeros(nProtocols, numel(tissues), numel(etaFine));
for iProtocol = 1:nProtocols
    for iTissue = 1:numel(tissues)
        medianFine(iProtocol, iTissue, :) = interp1(etaGrid(:), squeeze(medianR1(iProtocol, iTissue, :)), etaFine, ...
            'linear');
    end
end
% anchor of each tissue from all protocols, and its range when one protocol is left out
[etaAnchor, R1Anchor, etaLow, etaHigh, R1Low, R1High] = deal(zeros(numel(tissues), 1));
for iTissue = 1:numel(tissues)
    [etaAnchor(iTissue), R1Anchor(iTissue)] = anchor(medianFine(:, iTissue, :), etaFine);
    [etaLeaveOneOut, R1LeaveOneOut]         = deal(zeros(nProtocols, 1));
    for leftOut = 1:nProtocols
        [etaLeaveOneOut(leftOut), R1LeaveOneOut(leftOut)] = anchor(medianFine(setdiff(1:nProtocols, leftOut), ...
            iTissue, :), etaFine);
    end
    [etaLow(iTissue), etaHigh(iTissue), R1Low(iTissue), R1High(iTissue)] = deal(min(etaLeaveOneOut), ...
        max(etaLeaveOneOut), min(R1LeaveOneOut), ...
        max(R1LeaveOneOut));
end
anchors = table(string(tissues(:)), R1Anchor, etaAnchor, R1Low, R1High, etaLow, etaHigh, 'VariableNames', ...
    {'tissue', 'R1', 'eta', 'R1_lo', 'R1_hi', 'eta_lo', 'eta_hi'});

% --- the line through the three anchors, stored on the default R1 range ---
lineCoefficients = polyfit(R1Anchor, etaAnchor, 1);
etaLine          = atr.eta_line('Coefficients', [lineCoefficients(2) lineCoefficients(1)]);
scan             = struct('med', medianR1, 'etaGrid', etaGrid, 'tissues', {tissues});
end

function [etaMin, R1Mean] = anchor(medianFine, etaFine)
% eta of minimal variance across the protocols, and the mean R1 there (M: protocols x 1 x eta).
variances     = squeeze(var(medianFine, 0, 1));
[~, iMinimum] = min(variances);
etaMin        = etaFine(iMinimum);
R1Mean        = mean(medianFine(:, 1, iMinimum));
end
