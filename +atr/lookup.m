function [R1, eta, outOfRange] = lookup(contrasts, sequence, options)
%LOOKUP R1 from the MP2RAGE contrasts by a model look-up (UNI 1D, weighted 2D or ATR 1D; optional B1+, eta(R1)).
%   R1 = atr.lookup(contrasts, sequence) returns R1 [1/s] of the voxels in contrasts, a struct with the vectors
%   contrasts.uni, contrasts.dsr and contrasts.atr (from atr.contrasts, same length; only those the methods need, e.g.
%   contrasts.atr for ATR1D), for the sequence (atr.sequence), with the ATR 1D look-up, B1+ = 1 and a constant
%   inversion efficiency 0.96.
%
%   Options
%     'Method'   cell of look-ups, one output column each (default {'ATR1D'}):
%                'UNI1D'   UNI on its monotonic branch around R1 = 1 s^-1 (the classic MP2RAGE look-up)
%                'UNIw2D'  nearest (UNI, DSR) table point, UNI-weighted distance (weights 'Weights'.UNIw2D)
%                'DSRw2D'  nearest (UNI, DSR) table point, DSR-weighted distance (weights 'Weights'.DSRw2D)
%                'ATR1D'   ATR on its monotonic segment around R1 = 1 s^-1, circular (values beyond it are clamped)
%     'B1'       relative B1+ per voxel (same length as the contrasts); values <= 0 or NaN mean "unknown" and use 1.
%                Empty (default): one table at B1+ = 1. Given: tables on 'B1Grid', linear in B1+ between them.
%     'Eta'      constant inversion efficiency (default 0.96), or an eta(R1) line from atr.eta_line. With a line,
%                R1 and eta are solved self-consistently per voxel, eta = line(R1(eta)), on 'EtaGrid'.
%     'R1Grid'   R1 grid of the tables (default (0.02:0.0005:5)')
%     'B1Grid'   B1+ grid (default 0.4:0.02:1.6)
%     'EtaGrid'  eta grid for eta(R1) (default 0.70:0.025:1.00)
%     'Weights'  struct with UNIw2D ([100 1]) and DSRw2D ([1 100])
%
%   Outputs
%     R1          number of voxels x numel(Method)
%     eta         the eta used per voxel and method (constant, or the self-consistent value)
%     outOfRange  ATR values outside the valid segment (ATR1D, single table only; otherwise empty)
%
%   Example
%     [uni, dsr, a] = atr.contrasts(I1(mask), I2(mask));
%     R1 = atr.lookup(struct('uni', uni, 'dsr', dsr, 'atr', atrValue), sequence, 'B1', B1(mask), 'Eta', atr.eta_line());
%
%   See also atr.contrasts, atr.lookup_table, atr.eta_line, atr.r1_map.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    contrasts (1, 1) struct
    sequence (1, 1) struct
    options.Method cell = {'ATR1D'}
    options.B1          = []
    options.Eta         = 0.96
    options.R1Grid (:, 1) double  = (0.02:0.0005:5)'
    options.B1Grid (1, :) double  = 0.4:0.02:1.6
    options.EtaGrid (1, :) double = 0.70:0.025:1.00
    options.Weights (1, 1) struct = struct('UNIw2D', [100 1], 'DSRw2D', [1 100])
end

% --- voxel contrasts as columns (missing ones only matter for the methods that need them) ---
given = intersect({'uni', 'dsr', 'atr'}, fieldnames(contrasts));     % c may hold only the contrasts it needs (e.g. atr)
nVoxels  = numel(contrasts.(given{1}));
for field = {'uni', 'dsr', 'atr'}
    if isfield(contrasts, field{1})
        contrasts.(field{1}) = double(contrasts.(field{1})(:));
    else
        contrasts.(field{1}) = nan(nVoxels, 1);
    end
end
outOfRange = [];

% --- B1+ per voxel: unknown -> 1; the table bins and the weight of the upper table ---
useB1 = ~isempty(options.B1);
if useB1
    B1 = double(options.B1(:));
    B1(~(B1 > 0)) = 1;
    [lower, weightUpper] = b1_bins(B1, options.B1Grid);
end

% --- constant eta ---
if isnumeric(options.Eta)
    eta = repmat(options.Eta, nVoxels, numel(options.Method));
    if ~useB1
        % one table at B1+ = 1
        lookupTable      = atr.lookup_table(atr.signal(sequence, options.R1Grid, 'Eta', options.Eta), options.R1Grid);
        [R1, outOfRange] = apply_all(contrasts, (1:nVoxels)', lookupTable, options);
    else
        % tables on the B1+ grid, linear in B1+
        R1 = lookup_b1(contrasts, sequence, options.Eta, lower, weightUpper, options);
    end
    return
end

% --- eta(R1): R1 on the eta grid (with B1+ if given), stored in single precision as in the published maps ---
etaLine  = options.Eta;
nEta     = numel(options.EtaGrid);
nMethods = numel(options.Method);
R1All    = zeros(nVoxels, nMethods, nEta, 'single');
for iEta = 1:nEta
    if useB1
        R1All(:, :, iEta) = single(lookup_b1(contrasts, sequence, options.EtaGrid(iEta), lower, weightUpper, options));
    else
        lookupTable              = atr.lookup_table(atr.signal(sequence, options.R1Grid, 'Eta', ...
            options.EtaGrid(iEta)), options.R1Grid);
        R1All(:, :, iEta) = single(apply_all(contrasts, (1:nVoxels)', lookupTable, options));
    end
end

% --- per method: where does line(R1(eta)) - eta cross zero? ---
R1  = zeros(nVoxels, nMethods);
eta = zeros(nVoxels, nMethods);
for iMethod = 1:nMethods
    R1Eta = double(squeeze(R1All(:, iMethod, :)));
    if nVoxels == 1
        R1Eta = R1Eta(:)';                                 % squeeze of a single voxel gives a column
    end
    etaDifference = etaLine.eta(R1Eta) - options.EtaGrid;                  % falls with eta: one crossing
    positive      = etaDifference > 0;

    % bracketing grid points k, k + 1 and the linear crossing t in [0, 1]
    k           = min(max(sum(positive, 2), 1), nEta - 1);
    indexBelow  = sub2ind(size(etaDifference), (1:nVoxels)', k);
    indexAbove  = sub2ind(size(etaDifference), (1:nVoxels)', k + 1);
    weightAbove = etaDifference(indexBelow) ./ (etaDifference(indexBelow) - etaDifference(indexAbove));
    weightAbove(~isfinite(weightAbove)) = 0;
    weightAbove               = min(max(weightAbove, 0), 1);

    % no crossing inside the grid: take the end that the line points to
    weightAbove(all(positive, 2))  = 1;
    weightAbove(~any(positive, 2)) = 0;

    % R1 and eta at the crossing
    R1(:, iMethod)  = (1 - weightAbove) .* R1Eta(indexBelow) + weightAbove .* R1Eta(indexAbove);
    eta(:, iMethod) = options.EtaGrid(k)' + weightAbove * (options.EtaGrid(2) - options.EtaGrid(1));
end
end

function R1Methods = lookup_b1(contrasts, sequence, etaValue, lower, weightUpper, options)
% Look-ups with flip angles scaled by B1+: each voxel uses the tables of its two neighbouring B1+ grid points.
nVoxels   = numel(contrasts.uni);
R1Methods = zeros(nVoxels, numel(options.Method));
for iB1 = 1:numel(options.B1Grid)
    % voxels that use table iB1: as the lower table (weight 1 - w) or as the upper table (weight w)
    selected = [find(lower == iB1); find(lower == iB1 - 1)];
    if isempty(selected)
        continue
    end
    weight = [1 - weightUpper(lower == iB1); weightUpper(lower == iB1 - 1)];

    % table at this B1+ and the weighted contribution
    lookupTable         = atr.lookup_table(atr.signal(sequence, options.R1Grid, 'B1', options.B1Grid(iB1), 'Eta', ...
        etaValue), options.R1Grid);
    R1Methods(selected, :) = R1Methods(selected, :) + weight .* apply_all(contrasts, selected, lookupTable, options);
end
end

function [lower, weightUpper] = b1_bins(B1, B1Grid)
% Lower grid index and linear weight of the upper grid point for each B1+ (clipped to the grid).
B1          = min(max(B1, B1Grid(1)), B1Grid(end));
step        = B1Grid(2) - B1Grid(1);
lower       = min(floor((B1 - B1Grid(1)) / step) + 1, numel(B1Grid) - 1);
weightUpper = (B1 - B1Grid(lower)') / step;
end

function [R1Methods, outOfRange] = apply_all(contrasts, selected, lookupTable, options)
% All requested look-ups of the voxels selected with one table.
R1Methods  = zeros(numel(selected), numel(options.Method));
outOfRange = [];
for iMethod = 1:numel(options.Method)
    switch options.Method{iMethod}
        case 'UNI1D'
            R1Methods(:, iMethod) = apply_uni(contrasts.uni(selected), lookupTable);
        case {'UNIw2D', 'DSRw2D'}
            R1Methods(:, iMethod) = apply_weighted_2d(contrasts.uni(selected), contrasts.dsr(selected), ...
                lookupTable, options.Weights.(options.Method{iMethod})(:)');
        case 'ATR1D'
            [R1Methods(:, iMethod), outOfRange] = apply_atr(contrasts.atr(selected), lookupTable);
        otherwise
            error('atr:lookup', 'Unknown method %s.', options.Method{iMethod});
    end
end
end

function R1 = apply_uni(uni, lookupTable)
% UNI 1D: clamp to the branch and interpolate linearly.
R1 = interp1(lookupTable.uniU, lookupTable.uniR, min(max(uni, lookupTable.uniU(1)), lookupTable.uniU(end)), 'linear');
end

function R1 = apply_weighted_2d(uni, dsr, lookupTable, weights)
% Weighted 2D: R1 of the nearest (UNI, DSR) table point, distances scaled by weights / norm(weights).
scale = weights / norm(weights);
R1    = lookupTable.R1Vector(knnsearch([lookupTable.UNI lookupTable.DSR] .* scale, [uni(:) dsr(:)] .* scale));
end

function [R1, outOfRange] = apply_atr(atrValue, lookupTable)
% ATR 1D: circular look-up on the valid segment.
lookupTableATR = lookupTable.ATRUnwrapped(lookupTable.ATRValid);
lookupTableR1  = lookupTable.R1Vector(lookupTable.ATRValid);
if lookupTableATR(end) < lookupTableATR(1)
    % make the segment increasing for interp1
    lookupTableATR = flipud(lookupTableATR);
    lookupTableR1  = flipud(lookupTableR1);
end

% move each ATR value into the period of the table (ATR is an angle / 2 pi)
low        = lookupTableATR(1);
high       = lookupTableATR(end);
atrWrapped = low + mod(double(atrValue) - low, 1);

% values in the gap not covered by the table go to the nearer end (split at the middle of the gap)
gapMiddle = high + (1 - (high - low)) / 2;
atrWrapped(atrWrapped > gapMiddle) = atrWrapped(atrWrapped > gapMiddle) - 1;
outOfRange = atrWrapped < low | atrWrapped > high;
atrWrapped = min(max(atrWrapped, low), high);

% linear interpolation; NaN stays NaN
R1                  = interp1(lookupTableATR, lookupTableR1, atrWrapped, 'linear');
R1(isnan(atrValue)) = NaN;
end
