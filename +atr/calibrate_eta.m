function [anchors, line, scan] = calibrate_eta(series, opts)
%CALIBRATE_ETA Calibrate the eta(R1) line from two or more MP2RAGE protocols of one subject.
%   [anchors, line] = atr.calibrate_eta(series) finds, for CSF, GM and WM, the constant inversion efficiency eta at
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
%     line     the line through the anchors (atr.eta_line), to pass to atr.lookup or atr.r1map with 'Eta'
%     scan     the medians per protocol, tissue and eta (scan.med), and the eta grid (scan.etaGrid)
%
%   Example
%     s(1) = struct('inv1', {{'A_inv-1_part-real.nii.gz', 'A_inv-1_part-imag.nii.gz'}}, ...
%                   'inv2', {{'A_inv-2_part-real.nii.gz', 'A_inv-2_part-imag.nii.gz'}}, 'seq', 'A_inv-1.json', ...
%                   'GM', 'A_label-GM_probseg.nii.gz', 'WM', 'A_label-WM_probseg.nii.gz', ...
%                   'CSF', 'A_label-CSF_probseg.nii.gz', 'B1', 'A_desc-B1inMP2RAGE_TB1map.nii.gz');
%     s(2) = ...;                               % the same for protocol B (and more)
%     [anchors, line] = atr.calibrate_eta(s);
%     atr.r1map(..., 'Eta', line);
%
%   See also atr.eta_line, atr.lookup, atr.segment_r1.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    series struct
    opts.EtaGrid (1, :) double      = 0.70 + (0:12) * 0.025
    opts.Threshold (1, 1) double    = 0.9
    opts.CSFThreshold (1, 1) double = 0.95
    opts.CSFMaxR1 (1, 1) double     = 0.4
    opts.NSample (1, 1) double      = 30000
    opts.Seed                       = 3
    opts.B1Grid (1, :) double       = 0.30 + (0:75) * 0.02
    opts.R1Grid (:, 1) double       = (0.02:0.0005:5)'
end
if numel(series) < 2
    error('atr:calibrate_eta', 'Give at least two protocols: eta is the value that makes them agree.');
end
if ~isempty(opts.Seed)
    rng('default');                              % SPM may have switched to the legacy generator
    rng(opts.Seed);
end
tissues = {'CSF', 'GM', 'WM'};
E       = opts.EtaGrid;
nP      = numel(series);
med     = nan(nP, numel(tissues), numel(E));

for ip = 1:nP
    s = series(ip);
    % --- ATR contrast of the series ---
    I1 = atr.read_image(s.inv1);
    I2 = atr.read_image(s.inv2);
    if isfield(s, 'uni') && ~isempty(s.uni)
        [~, ~, A] = atr.contrasts(I1, I2, 'ScannerUNI', atr.read_image(s.uni));
    else
        [~, ~, A] = atr.contrasts(I1, I2);
    end
    clear I1 I2
    seq = atr.sequence(s.seq);

    % --- B1+ and where it is valid (without a map: B1+ = 1 everywhere) ---
    if isfield(s, 'B1') && ~isempty(s.B1)
        B1 = atr.read_image(s.B1);
        if isfield(s, 'B1Valid') && ~isempty(s.B1Valid)
            ok = atr.read_image(s.B1Valid) > 0.5;
        else
            ok = B1 > 0;
        end
        b1Opt = {'B1Grid', opts.B1Grid};
    else
        B1    = ones(size(A));
        ok    = true(size(A));
        b1Opt = {};
    end

    % --- tissue masks; CSF also needs R1 < CSFMaxR1 (free of partial volume) ---
    c   = cellfun(@(f) atr.read_image(s.(f)), {'GM', 'WM', 'CSF'}, 'UniformOutput', false);
    csf = c{3} > opts.CSFThreshold & ok;
    if isfield(s, 'R1') && ~isempty(s.R1)
        R1map = atr.read_image(s.R1);
        csf   = csf & R1map < opts.CSFMaxR1;
    else
        % R1 at eta 0.96 of the CSF candidates only
        idx = find(csf);
        r   = atr.lookup(struct('atr', A(idx)), seq, 'B1', B1(idx), 'Eta', 0.96, 'R1Grid', opts.R1Grid, b1Opt{:});
        csf(idx(r >= opts.CSFMaxR1)) = false;
    end
    masks = {csf, c{1} > opts.Threshold & ok, c{2} > opts.Threshold & ok};

    % --- random sample per tissue (in the order CSF, GM, WM) ---
    idx = cell(1, 3);
    for it = 1:3
        v       = find(masks{it});
        idx{it} = v(randperm(numel(v), min(opts.NSample, numel(v))));
    end
    sel      = vertcat(idx{:});
    tissueOf = repelem(1:3, cellfun(@numel, idx))';

    % --- median R1 per tissue for every constant eta (one look-up per eta for all samples) ---
    for ie = 1:numel(E)
        if isempty(b1Opt)
            r = atr.lookup(struct('atr', A(sel)), seq, 'Eta', E(ie), 'R1Grid', opts.R1Grid);
        else
            r = atr.lookup(struct('atr', A(sel)), seq, 'B1', B1(sel), 'Eta', E(ie), 'R1Grid', opts.R1Grid, b1Opt{:});
        end
        for it = 1:3
            med(ip, it, ie) = median(r(tissueOf == it));
        end
    end
    fprintf('calibrate_eta: protocol %d of %d done\n', ip, nP);
end

% --- anchors: eta of minimal cross-protocol variance (0.001 grid), with leave-one-protocol-out ranges ---
Ef = (min(E):0.001:max(E))';
M  = zeros(nP, numel(tissues), numel(Ef));
for ip = 1:nP
    for it = 1:numel(tissues)
        M(ip, it, :) = interp1(E(:), squeeze(med(ip, it, :)), Ef, 'linear');
    end
end
[eA, rA, eLo, eHi, rLo, rHi] = deal(zeros(numel(tissues), 1));
for it = 1:numel(tissues)
    [eA(it), rA(it)] = anchor(M(:, it, :), Ef);
    [ef, rf]         = deal(zeros(nP, 1));
    for po = 1:nP
        [ef(po), rf(po)] = anchor(M(setdiff(1:nP, po), it, :), Ef);
    end
    [eLo(it), eHi(it), rLo(it), rHi(it)] = deal(min(ef), max(ef), min(rf), max(rf));
end
anchors = table(string(tissues(:)), rA, eA, rLo, rHi, eLo, eHi, 'VariableNames', ...
    {'tissue', 'R1', 'eta', 'R1_lo', 'R1_hi', 'eta_lo', 'eta_hi'});

% --- the line through the three anchors, stored on the default R1 range ---
p    = polyfit(rA, eA, 1);
line = atr.eta_line('Coefficients', [p(2) p(1)]);
scan = struct('med', med, 'etaGrid', E, 'tissues', {tissues});
end

function [e, r] = anchor(M, Ef)
% eta of minimal variance across the protocols, and the mean R1 there (M: protocols x 1 x eta).
v      = squeeze(var(M, 0, 1));
[~, j] = min(v);
e      = Ef(j);
r      = mean(M(:, 1, j));
end
