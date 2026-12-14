function [kappa, sdWM, kappas] = nlm_match(R1, gmProbability, wmProbability, targetSD, options)
%NLM_MATCH NLM strength that gives an R1 map a chosen noise level in white matter.
%   kappa = atr.nlm_match(R1, gmProbability, wmProbability, targetSD) filters the R1 map with atr.nlm_filter at every
%   kappa of 'Kappas', measures the robust SD (1.4826 x median absolute deviation) of R1 in the WM core (wmProbability >
%   0.95) after each, and interpolates linearly the kappa at which it equals targetSD. Use it to give a high-resolution
%   map the noise level of a lower-resolution one, with targetSD the robust SD of the reference map's WM core:
%     targetSD = 1.4826 * mad(R1At900(wmProbabilityAt900 > 0.95), 1);
%   [kappa, sdWM, kappas] = atr.nlm_match(...) also returns the measured WM SD for each kappa of the calibration.
%   kappa is NaN when targetSD lies outside the measured range.
%
%   Options
%     'Kappas'   kappas of the calibration (default [0 0.3:0.1:1]; 0 = unfiltered)
%     'Head', 'H', 'SearchRadius', 'CoreThreshold', 'Backend'   passed to atr.nlm_filter
%
%   Example
%     targetSD = 1.4826 * mad(R1At900(wmProbabilityAt900 > 0.95), 1);
%     kappa = atr.nlm_match(R1, gmProbability, wmProbability, targetSD, 'Head', head06, 'Backend', 'metal');
%     R1Filtered = atr.nlm_filter(R1, gmProbability, wmProbability, 'Kappa', kappa, 'Head', head06);
%
%   See also atr.nlm_filter.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    R1 (:, :, :) {mustBeNumeric}
    gmProbability (:, :, :) {mustBeNumeric}
    wmProbability (:, :, :) {mustBeNumeric}
    targetSD (1, 1) double {mustBePositive}
    options.Kappas (1, :) double {mustBeNonnegative} = [0 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0]
    options.Head logical               = true(0)
    options.H (1, 1) double            = 0.15
    options.SearchRadius (1, 1) double = 2
    options.CoreThreshold (1, 1) double = 0.95
    options.Backend (1, :) char         = 'cpu'
end

% --- WM core of the map ---
wm     = wmProbability > options.CoreThreshold;
kappas = options.Kappas;
sdWM   = zeros(size(kappas));

% --- filter at each kappa and measure the robust SD in the WM core ---
for k = 1:numel(kappas)
    R1Filtered = atr.nlm_filter(R1, gmProbability, wmProbability, 'Kappa', kappas(k), 'Head', options.Head, 'H', ...
        options.H, ...
        'SearchRadius', options.SearchRadius, 'CoreThreshold', options.CoreThreshold, 'Backend', options.Backend);
    x       = double(R1Filtered(wm));
    sdWM(k) = 1.4826 * median(abs(x - median(x)));
end

% --- kappa at the target SD (SD falls with kappa; repeated values are dropped) ---
[u, iUnique] = unique(sdWM);
kappa        = interp1(u, kappas(iUnique), targetSD, 'linear');
end
