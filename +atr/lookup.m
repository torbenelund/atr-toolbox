function [R1, eta, outOfRange] = lookup(c, seq, opts)
%LOOKUP R1 from the MP2RAGE contrasts with a model look-up: UNI 1D, weighted 2D or ATR 1D, optionally with B1+ and
%eta(R1).
%   R1 = atr.lookup(c, seq) returns R1 [1/s] of the voxels in c, a struct with the vectors c.uni, c.dsr and c.atr
%   (from atr.contrasts, same length; only those the methods need, e.g. c.atr for ATR1D), for the sequence seq
%   (atr.sequence), with the ATR 1D look-up, B1+ = 1 and a constant inversion efficiency 0.96.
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
%     R1 = atr.lookup(struct('uni', uni, 'dsr', dsr, 'atr', a), seq, 'B1', B1(mask), 'Eta', atr.eta_line());
%
%   See also atr.contrasts, atr.lut, atr.eta_line, atr.r1map.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    c (1, 1) struct
    seq (1, 1) struct
    opts.Method cell           = {'ATR1D'}
    opts.B1                    = []
    opts.Eta                   = 0.96
    opts.R1Grid (:, 1) double  = (0.02:0.0005:5)'
    opts.B1Grid (1, :) double  = 0.4:0.02:1.6
    opts.EtaGrid (1, :) double = 0.70:0.025:1.00
    opts.Weights (1, 1) struct = struct('UNIw2D', [100 1], 'DSRw2D', [1 100])
end

% --- voxel contrasts as columns (missing ones only matter for the methods that need them) ---
given = intersect({'uni', 'dsr', 'atr'}, fieldnames(c));     % c may hold only the contrasts it needs (e.g. atr)
nVox  = numel(c.(given{1}));
for f = {'uni', 'dsr', 'atr'}
    if isfield(c, f{1})
        c.(f{1}) = double(c.(f{1})(:));
    else
        c.(f{1}) = nan(nVox, 1);
    end
end
outOfRange = [];

% --- B1+ per voxel: unknown -> 1; the table bins and the weight of the upper table ---
useB1 = ~isempty(opts.B1);
if useB1
    b = double(opts.B1(:));
    b(~(b > 0)) = 1;
    [lower, weightUpper] = b1_bins(b, opts.B1Grid);
end

% --- constant eta ---
if isnumeric(opts.Eta)
    eta = repmat(opts.Eta, nVox, numel(opts.Method));
    if ~useB1
        % one table at B1+ = 1
        L                = atr.lut(atr.signal(seq, opts.R1Grid, 'Eta', opts.Eta), opts.R1Grid);
        [R1, outOfRange] = apply_all(c, (1:nVox)', L, opts);
    else
        % tables on the B1+ grid, linear in B1+
        R1 = lookup_b1(c, seq, opts.Eta, lower, weightUpper, opts);
    end
    return
end

% --- eta(R1): R1 on the eta grid (with B1+ if given), stored in single precision as in the published maps ---
line     = opts.Eta;
nEta     = numel(opts.EtaGrid);
nMethods = numel(opts.Method);
Rall     = zeros(nVox, nMethods, nEta, 'single');
for ie = 1:nEta
    if useB1
        Rall(:, :, ie) = single(lookup_b1(c, seq, opts.EtaGrid(ie), lower, weightUpper, opts));
    else
        L              = atr.lut(atr.signal(seq, opts.R1Grid, 'Eta', opts.EtaGrid(ie)), opts.R1Grid);
        Rall(:, :, ie) = single(apply_all(c, (1:nVox)', L, opts));
    end
end

% --- per method: where does line(R1(eta)) - eta cross zero? ---
R1  = zeros(nVox, nMethods);
eta = zeros(nVox, nMethods);
for m = 1:nMethods
    Rm = double(squeeze(Rall(:, m, :)));
    if nVox == 1
        Rm = Rm(:)';                                 % squeeze of a single voxel gives a column
    end
    g        = line.eta(Rm) - opts.EtaGrid;                  % falls with eta: one crossing
    positive = g > 0;

    % bracketing grid points k, k + 1 and the linear crossing t in [0, 1]
    k               = min(max(sum(positive, 2), 1), nEta - 1);
    ii              = sub2ind(size(g), (1:nVox)', k);
    jj              = sub2ind(size(g), (1:nVox)', k + 1);
    t               = g(ii) ./ (g(ii) - g(jj));
    t(~isfinite(t)) = 0;
    t               = min(max(t, 0), 1);

    % no crossing inside the grid: take the end that the line points to
    t(all(positive, 2))  = 1;
    t(~any(positive, 2)) = 0;

    % R1 and eta at the crossing
    R1(:, m)  = (1 - t) .* Rm(ii) + t .* Rm(jj);
    eta(:, m) = opts.EtaGrid(k)' + t * (opts.EtaGrid(2) - opts.EtaGrid(1));
end
end

function R = lookup_b1(c, seq, etaValue, lower, weightUpper, opts)
% Look-ups with flip angles scaled by B1+: each voxel uses the tables of its two neighbouring B1+ grid points.
nVox = numel(c.uni);
R    = zeros(nVox, numel(opts.Method));
for kk = 1:numel(opts.B1Grid)
    % voxels that use table kk: as the lower table (weight 1 - w) or as the upper table (weight w)
    sel = [find(lower == kk); find(lower == kk - 1)];
    if isempty(sel)
        continue
    end
    wk = [1 - weightUpper(lower == kk); weightUpper(lower == kk - 1)];

    % table at this B1+ and the weighted contribution
    L         = atr.lut(atr.signal(seq, opts.R1Grid, 'B1', opts.B1Grid(kk), 'Eta', etaValue), opts.R1Grid);
    R(sel, :) = R(sel, :) + wk .* apply_all(c, sel, L, opts);
end
end

function [lower, weightUpper] = b1_bins(b, B1Grid)
% Lower grid index and linear weight of the upper grid point for each B1+ (clipped to the grid).
b           = min(max(b, B1Grid(1)), B1Grid(end));
step        = B1Grid(2) - B1Grid(1);
lower       = min(floor((b - B1Grid(1)) / step) + 1, numel(B1Grid) - 1);
weightUpper = (b - B1Grid(lower)') / step;
end

function [R, outOfRange] = apply_all(c, sel, L, opts)
% All requested look-ups of the voxels sel with one table.
R          = zeros(numel(sel), numel(opts.Method));
outOfRange = [];
for m = 1:numel(opts.Method)
    switch opts.Method{m}
        case 'UNI1D'
            R(:, m) = apply_uni(c.uni(sel), L);
        case {'UNIw2D', 'DSRw2D'}
            R(:, m) = apply_weighted_2d(c.uni(sel), c.dsr(sel), L, opts.Weights.(opts.Method{m})(:)');
        case 'ATR1D'
            [R(:, m), outOfRange] = apply_atr(c.atr(sel), L);
        otherwise
            error('atr:lookup', 'Unknown method %s.', opts.Method{m});
    end
end
end

function R1 = apply_uni(uni, L)
% UNI 1D: clamp to the branch and interpolate linearly.
R1 = interp1(L.uniU, L.uniR, min(max(uni, L.uniU(1)), L.uniU(end)), 'linear');
end

function R1 = apply_weighted_2d(uni, dsr, L, weights)
% Weighted 2D: R1 of the nearest (UNI, DSR) table point, distances scaled by weights / norm(weights).
scale = weights / norm(weights);
R1    = L.R1Vector(knnsearch([L.UNI L.DSR] .* scale, [uni(:) dsr(:)] .* scale));
end

function [R1, outOfRange] = apply_atr(atrValue, L)
% ATR 1D: circular look-up on the valid segment.
lutATR = L.ATRUnwrapped(L.ATRValid);
lutR1  = L.R1Vector(L.ATRValid);
if lutATR(end) < lutATR(1)
    % make the segment increasing for interp1
    lutATR = flipud(lutATR);
    lutR1  = flipud(lutR1);
end

% move each ATR value into the period of the table (ATR is an angle / 2 pi)
lo = lutATR(1);
hi = lutATR(end);
a  = lo + mod(double(atrValue) - lo, 1);

% values in the gap not covered by the table go to the nearer end (split at the middle of the gap)
gapMiddle = hi + (1 - (hi - lo)) / 2;
a(a > gapMiddle) = a(a > gapMiddle) - 1;
outOfRange = a < lo | a > hi;
a          = min(max(a, lo), hi);

% linear interpolation; NaN stays NaN
R1                  = interp1(lutATR, lutR1, a, 'linear');
R1(isnan(atrValue)) = NaN;
end
