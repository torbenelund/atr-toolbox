function [R1, eta, outOfRange] = lookup(contrasts, sequence, options)
%LOOKUP R1 from the MP2RAGE contrasts by a model look-up (UNI 1D, weighted 2D or ATR 1D; optional B1+ and eta(R1)).
%   R1 = atr.lookup(contrasts, sequence)
%   [R1, eta, outOfRange] = atr.lookup(contrasts, sequence, 'Method', methods, 'B1', B1, 'Eta', eta)
%
%   Inputs
%     contrasts    struct of the voxels' contrasts (from atr.model.contrasts), vectors of equal length nVoxels; only
%                  those the methods need: .uni (UNI1D, UNIw2D, DSRw2D), .dsr (UNIw2D, DSRw2D), .atr (ATR1D)
%     sequence     struct of sequence parameters from atr.model.sequence
%
%   Options
%     'Method'     cell of look-ups, one output column each (default {'ATR1D'}):
%                  'UNI1D'   UNI on its monotonic branch around R1 = 1 s^-1 (the classic MP2RAGE look-up)
%                  'UNIw2D'  nearest (UNI, DSR) table point, UNI-weighted distance (weights 'Weights'.UNIw2D)
%                  'DSRw2D'  nearest (UNI, DSR) table point, DSR-weighted distance (weights 'Weights'.DSRw2D)
%                  'ATR1D'   ATR on its monotonic segment around R1 = 1 s^-1, circular (values beyond it are clamped).
%                            ATR folds back only beyond R1 of about 10 s^-1 (T1 < 0.1 s), where no tissue lies, so
%                            ignoring that second branch loses nothing; values in the gap are noise (outOfRange)
%     'B1'         vector of relative B1+ per voxel (length nVoxels); values <= 0 or NaN mean unknown and use 1.
%                  Default []: one table at B1+ = 1. Given: tables on 'B1Grid', linear in B1+ between them
%     'Eta'        inversion efficiency: one number (default 0.96), or an eta(R1) line from atr.eta.make_line, with
%                  which R1 and eta are solved self-consistently per voxel, eta = line(R1(eta)), on 'EtaGrid'
%     'R1Grid'     column of R1 values of the tables [1/s] (default (0.02:0.0005:5)')
%     'B1Grid'     equally spaced B1+ values of the tables (default 0.4:0.02:1.6)
%     'EtaGrid'    equally spaced eta values for eta(R1) (default 0.70:0.025:1.00)
%     'Weights'    struct with the distance weights [UNI DSR] of the 2D look-ups, .UNIw2D (default [100 1]) and
%                  .DSRw2D (default [1 100])
%
%   Outputs
%     R1           nVoxels x numel(Method), R1 [1/s] per voxel and method
%     eta          nVoxels x numel(Method), the inversion efficiency used (constant, or the self-consistent value)
%     outOfRange   nVoxels x 1 logical, ATR values outside the valid segment (ATR1D with a single table, i.e.
%                  constant eta and no 'B1'; otherwise empty)
%
%   Example
%     [uni, dsr, atrValue] = atr.model.contrasts(I1(mask), I2(mask));
%     R1 = atr.lookup(struct('uni', uni, 'dsr', dsr, 'atr', atrValue), sequence, 'B1', B1Map(mask), ...
%         'Eta', atr.eta.make_line());
%
%   See also atr.model, atr.eta.make_line, atr.r1_map.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    contrasts (1, 1) struct
    sequence (1, 1) struct
    options.Method cell                                 = {'ATR1D'}
    options.B1 {mustBeNumeric}                          = []
    options.Eta                                         = 0.96
    options.R1Grid (:, 1) double                        = (0.02:0.0005:5)'
    options.B1Grid (1, :) double {must_be_equal_steps}  = 0.4:0.02:1.6
    options.EtaGrid (1, :) double {must_be_equal_steps} = 0.70:0.025:1.00
    options.Weights (1, 1) struct                       = struct('UNIw2D', [100 1], 'DSRw2D', [1 100])
end

% --- the inversion efficiency: one number, or a line from atr.eta.make_line ---
isConstantEta = isnumeric(options.Eta);
if isConstantEta && ~isscalar(options.Eta)
    error('atr:lookup', 'Eta must be one number or an eta(R1) line (atr.eta.make_line), not a vector.');
end
if ~isConstantEta && ~(isstruct(options.Eta) && isfield(options.Eta, 'eta'))
    error('atr:lookup', 'Eta must be one number or an eta(R1) line (atr.eta.make_line).');
end

% --- voxel contrasts as columns (missing ones only matter for the methods that need them) ---
given = intersect({'uni', 'dsr', 'atr'}, fieldnames(contrasts));
if isempty(given)
    error('atr:lookup', 'contrasts must have a field uni, dsr or atr (see atr.model.contrasts).');
end
nVoxels = numel(contrasts.(given{1}));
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
    B1                 = double(options.B1(:));
    B1(~(B1 > 0))      = 1;
    [iLower, wUpper]   = grid_bins(B1, options.B1Grid);
end

% --- constant eta: one table (B1+ = 1) or tables on the B1+ grid ---
if isConstantEta
    eta = repmat(options.Eta, nVoxels, numel(options.Method));
    if ~useB1
        lookupTable      = atr.model.lookup_table(atr.model.signal(sequence, options.R1Grid, 'Eta', options.Eta), ...
            options.R1Grid);
        [R1, outOfRange] = apply_all(contrasts, (1:nVoxels)', lookupTable, options);
    else
        R1 = lookup_b1(contrasts, sequence, options.Eta, iLower, wUpper, options);
    end
    return
end

% --- eta(R1): R1 for every eta of the grid, stored in single precision as in the published maps ---
etaLine  = options.Eta;
nEta     = numel(options.EtaGrid);
nMethods = numel(options.Method);
R1AllEta = zeros(nVoxels, nMethods, nEta, 'single');
for iEta = 1:nEta
    if useB1
        R1AllEta(:, :, iEta) = single(lookup_b1(contrasts, sequence, options.EtaGrid(iEta), iLower, wUpper, ...
            options));
    else
        lookupTable          = atr.model.lookup_table(atr.model.signal(sequence, options.R1Grid, 'Eta', ...
            options.EtaGrid(iEta)), options.R1Grid);
        R1AllEta(:, :, iEta) = single(apply_all(contrasts, (1:nVoxels)', lookupTable, options));
    end
end

% --- per method: where does line(R1(eta)) - eta cross zero? ---
R1  = zeros(nVoxels, nMethods);
eta = zeros(nVoxels, nMethods);
for iMethod = 1:nMethods
    % R1 of every voxel (rows) at every eta of the grid (columns)
    R1OfEta = double(squeeze(R1AllEta(:, iMethod, :)));
    if nVoxels == 1
        R1OfEta = R1OfEta(:)';                                  % squeeze of a single voxel gives a column
    end
    % the line's eta minus the grid eta falls with eta: one crossing
    etaDifference = etaLine.eta(R1OfEta) - options.EtaGrid;
    positive      = etaDifference > 0;

    % bracketing grid points iBelow, iBelow + 1 and the linear crossing weightAbove in [0, 1]
    iBelow      = min(max(sum(positive, 2), 1), nEta - 1);
    indexBelow  = sub2ind(size(etaDifference), (1:nVoxels)', iBelow);
    indexAbove  = sub2ind(size(etaDifference), (1:nVoxels)', iBelow + 1);
    weightAbove = etaDifference(indexBelow) ./ (etaDifference(indexBelow) - etaDifference(indexAbove));
    weightAbove(~isfinite(weightAbove)) = 0;
    weightAbove = min(max(weightAbove, 0), 1);

    % no crossing inside the grid: take the end that the line points to
    weightAbove(all(positive, 2))  = 1;
    weightAbove(~any(positive, 2)) = 0;

    % R1 and eta at the crossing
    R1(:, iMethod)  = (1 - weightAbove) .* R1OfEta(indexBelow) + weightAbove .* R1OfEta(indexAbove);
    eta(:, iMethod) = options.EtaGrid(iBelow)' + weightAbove * (options.EtaGrid(2) - options.EtaGrid(1));
end
end

% =====================================================================================================================

function R1Methods = lookup_b1(contrasts, sequence, etaValue, iLower, wUpper, options)
% Look-ups with flip angles scaled by B1+: each voxel uses the tables of its two neighbouring B1+ grid points.
nVoxels   = numel(contrasts.uni);
R1Methods = zeros(nVoxels, numel(options.Method));
for iB1 = 1:numel(options.B1Grid)
    % voxels that use table iB1: as the lower table (weight 1 - w) or as the upper table (weight w)
    selected = [find(iLower == iB1); find(iLower == iB1 - 1)];
    if isempty(selected)
        continue
    end
    weight = [1 - wUpper(iLower == iB1); wUpper(iLower == iB1 - 1)];

    % the table at this B1+ and its weighted contribution
    lookupTable            = atr.model.lookup_table(atr.model.signal(sequence, options.R1Grid, ...
        'B1', options.B1Grid(iB1), 'Eta', etaValue), options.R1Grid);
    R1Methods(selected, :) = R1Methods(selected, :) + weight .* apply_all(contrasts, selected, lookupTable, options);
end
end

function [iLower, wUpper] = grid_bins(values, valueGrid)
% Lower grid index and linear weight of the upper grid point for each value (clipped to the grid).
values = min(max(values, valueGrid(1)), valueGrid(end));
step   = valueGrid(2) - valueGrid(1);
iLower = min(floor((values - valueGrid(1)) / step) + 1, numel(valueGrid) - 1);
wUpper = (values - valueGrid(iLower)') / step;
end

function [R1Methods, outOfRange] = apply_all(contrasts, selected, lookupTable, options)
% All requested look-ups of the selected voxels with one table.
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
            [R1Methods(:, iMethod), outOfRange] = atr.model.apply_atr(contrasts.atr(selected), lookupTable);
        otherwise
            error('atr:lookup', 'Unknown method %s (UNI1D, UNIw2D, DSRw2D or ATR1D).', options.Method{iMethod});
    end
end
end

function R1 = apply_uni(uni, lookupTable)
% UNI 1D: clamp to the branch and interpolate linearly.
uniClamped = min(max(uni, lookupTable.uniU(1)), lookupTable.uniU(end));
R1         = interp1(lookupTable.uniU, lookupTable.uniR, uniClamped, 'linear');
end

function R1 = apply_weighted_2d(uni, dsr, lookupTable, weights)
% Weighted 2D: R1 of the nearest (UNI, DSR) table point, distances scaled by weights / norm(weights).
scale = weights / norm(weights);
R1    = lookupTable.R1Vector(knnsearch([lookupTable.UNI lookupTable.DSR] .* scale, [uni(:) dsr(:)] .* scale));
end

function must_be_equal_steps(values)
% Validator: a grid with equal steps (the bins of B1+ and eta assume it).
if numel(values) < 2 || any(abs(diff(values) - (values(2) - values(1))) > 1e-9)
    error('atr:lookup', 'The grid must have at least two values with equal steps.');
end
end
