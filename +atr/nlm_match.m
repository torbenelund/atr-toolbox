function [kappa, sdWM, kappas] = nlm_match(R, c1, c2, targetSD, opts)
%NLM_MATCH NLM strength that gives an R1 map a chosen noise level in white matter.
%   kappa = atr.nlm_match(R, c1, c2, targetSD) filters the R1 map R with atr.nlm_filter at every kappa of 'Kappas',
%   measures the robust SD (1.4826 x median absolute deviation) of R1 in the WM core (c2 > 0.95) after each, and
%   interpolates linearly the kappa at which it equals targetSD. Use it to give a high-resolution map the noise
%   level of a lower-resolution one, with targetSD the robust SD of the reference map's WM core:
%     targetSD = 1.4826 * mad(R09(c2_09 > 0.95), 1);
%   [kappa, sdWM, kappas] = atr.nlm_match(...) also returns the measured WM SD for each kappa of the calibration.
%   kappa is NaN when targetSD lies outside the measured range.
%
%   Options
%     'Kappas'   kappas of the calibration (default [0 0.3:0.1:1]; 0 = unfiltered)
%     'Head', 'H', 'SearchRadius', 'CoreThreshold', 'Backend'   passed to atr.nlm_filter
%
%   Example
%     target = 1.4826 * mad(R09(c2_09 > 0.95), 1);
%     kappa = atr.nlm_match(R06, c1_06, c2_06, target, 'Head', head06, 'Backend', 'metal');
%     F = atr.nlm_filter(R06, c1_06, c2_06, 'Kappa', kappa, 'Head', head06);
%
%   See also atr.nlm_filter.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    R (:, :, :) {mustBeNumeric}
    c1 (:, :, :) {mustBeNumeric}
    c2 (:, :, :) {mustBeNumeric}
    targetSD (1, 1) double {mustBePositive}
    opts.Kappas (1, :) double {mustBeNonnegative} = [0 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0]
    opts.Head logical                             = true(0)
    opts.H (1, 1) double                          = 0.15
    opts.SearchRadius (1, 1) double               = 2
    opts.CoreThreshold (1, 1) double              = 0.95
    opts.Backend (1, :) char                      = 'cpu'
end

% --- WM core of the map ---
wm     = c2 > opts.CoreThreshold;
kappas = opts.Kappas;
sdWM   = zeros(size(kappas));

% --- filter at each kappa and measure the robust SD in the WM core ---
for k = 1:numel(kappas)
    F = atr.nlm_filter(R, c1, c2, 'Kappa', kappas(k), 'Head', opts.Head, 'H', opts.H, ...
        'SearchRadius', opts.SearchRadius, 'CoreThreshold', opts.CoreThreshold, 'Backend', opts.Backend);
    x       = double(F(wm));
    sdWM(k) = 1.4826 * median(abs(x - median(x)));
end

% --- kappa at the target SD (SD falls with kappa; repeated values are dropped) ---
[u, iu] = unique(sdWM);
kappa   = interp1(u, kappas(iu), targetSD, 'linear');
end
