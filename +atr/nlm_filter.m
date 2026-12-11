function [F, noise] = nlm_filter(R, c1, c2, opts)
%NLM_FILTER Non-local means filter of an R1 map with a noise map from the grey and white matter cores.
%   F = atr.nlm_filter(R, c1, c2) filters the R1 map R (3-D) with a sigma-normalised NLM filter (patch 3^3, search
%   window 5^3). The noise map is linear in R1 between the noise of the GM and WM cores (c1 or c2 > 0.95, noise from
%   first differences of neighbouring voxels), limited to [0.5 min, 2 max] of the two, and scaled by 'Kappa'.
%   For each neighbour j: D = patch mean of (R_i - R_j)^2 / (S_i^2 + S_j^2), w = exp(-max(D - 1, 0) / h^2), and
%   F = (R + sum w R_j) / (1 + sum w). The centre weight is 1, so Kappa -> 0 returns R unfiltered.
%   [F, noise] = atr.nlm_filter(...) also returns the noise estimate: sigma [GM WM], R1ref [GM WM] and the map S.
%
%   Options
%     'Kappa'          scale of the noise map, i.e. filter strength (default 1); see atr.nlm_match
%     'Head'           voxels to filter (default all finite voxels); others keep their value and are no neighbours
%     'H'              NLM parameter h (default 0.15)
%     'SearchRadius'   half width of the search window (default 2, i.e. 5^3)
%     'CoreThreshold'  tissue probability of the GM and WM cores (default 0.95)
%     'Backend'        'cpu' (default, the reference) or 'metal' (Apple GPU, metal/nlm_c1_metal; differs from the
%                      CPU by single-precision rounding only)
%
%   Example
%     F = atr.nlm_filter(R1, atr.read_image('c1.nii'), atr.read_image('c2.nii'), 'Kappa', 0.6, 'Head', head);
%
%   See also atr.nlm_match, atr.segment_r1.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    R (:, :, :) {mustBeNumeric}
    c1 (:, :, :) {mustBeNumeric}
    c2 (:, :, :) {mustBeNumeric}
    opts.Kappa (1, 1) double {mustBeNonnegative}                    = 1
    opts.Head logical                                               = true(0)
    opts.H (1, 1) double                                            = 0.15
    opts.SearchRadius (1, 1) double {mustBeInteger, mustBePositive} = 2
    opts.CoreThreshold (1, 1) double                                = 0.95
    opts.Backend (1, :) char {mustBeMember(opts.Backend, {'cpu', 'metal'})} = 'cpu'
end

% --- voxels that are filtered and used as neighbours ---
R    = single(R);
head = opts.Head;
if isempty(head)
    head = true(size(R));
end
use = head & isfinite(R);

% --- noise map, linear in R1 between the GM and WM cores ---
[S, sigma, R1ref] = noise_map(R, c1, c2, opts.CoreThreshold);
noise             = struct('sigma', sigma, 'R1ref', R1ref, 'S', S);
if opts.Kappa == 0
    F = R;                                             % kappa 0: no filtering
    return
end

% --- filter input: excluded voxels are 0 with a huge noise level ---
Rf       = R;
Rf(~use) = 0;
Sk       = single(opts.Kappa * S);
Sk(~use) = 1e3;

% --- the filter on the CPU or the Apple GPU ---
if strcmp(opts.Backend, 'metal')
    F = nlm_c1_metal(Rf, Sk, opts.H, opts.SearchRadius, uint8(use));
else
    F = nlm_cpu(Rf, Sk, opts.H, opts.SearchRadius, use);
end
F(~head) = R(~head);                                   % outside the head: unchanged
end

function out = nlm_cpu(R, S, h, searchRadius, mask)
% Sigma-normalised NLM with centre weight 1 (CPU reference, single precision).
sz    = size(R);
r     = searchRadius + 1;
Rp    = padarray(R, [r r r], 'replicate');
Sp    = padarray(S, [r r r], 'replicate');
Mp    = padarray(single(mask), [r r r], 'replicate');
box   = ones(3, 3, 3, 'single') / 27;                    % patch 3^3
num   = R;                                               % centre weight 1
den   = ones(sz, 'single');
inner = {r + 1:sz(1) + r, r + 1:sz(2) + r, r + 1:sz(3) + r};
% --- one shift of the search window at a time ---
for dz = -searchRadius:searchRadius
    for dy = -searchRadius:searchRadius
        for dx = -searchRadius:searchRadius
            if dx == 0 && dy == 0 && dz == 0
                continue
            end
            Rs = circshift(Rp, [-dx -dy -dz]);
            Ss = circshift(Sp, [-dx -dy -dz]);
            Ms = circshift(Mp, [-dx -dy -dz]);
            % patch distance, normalised by the noise of both voxels
            D   = convn((Rp - Rs) .^ 2 ./ (Sp .^ 2 + Ss .^ 2), box, 'same');
            w   = exp(-max(D(inner{:}) - 1, 0) / h ^ 2) .* Ms(inner{:});
            num = num + w .* Rs(inner{:});
            den = den + w;
        end
    end
end
out = num ./ den;
end

function [S, sigma, R1ref] = noise_map(R, c1, c2, coreThreshold)
% Noise and median R1 of the GM and WM cores, and the noise map linear in (median-filtered) R1.
sigma = zeros(1, 2);
R1ref = zeros(1, 2);
cores = {c1 > coreThreshold, c2 > coreThreshold};
for t = 1:2
    sigma(t) = first_difference_noise(R, cores{t});
    R1ref(t) = median(R(cores{t}));
end
S = sigma(1) + (sigma(2) - sigma(1)) * (medfilt3(R) - R1ref(1)) / (R1ref(2) - R1ref(1));
S = min(max(S, 0.5 * min(sigma)), 2 * max(sigma));
end

function sigma = first_difference_noise(R, mask)
% Robust SD of the differences of neighbouring voxels in the mask (three axes), divided by sqrt(2).
differences = [];
for ax = 1:3
    shift       = [0 0 0];
    shift(ax)   = 1;
    both        = mask & circshift(mask, shift);
    d           = R - circshift(R, shift);
    differences = [differences; d(both)]; %#ok<AGROW> three axes
end
sigma = 1.4826 * median(abs(differences - median(differences))) / sqrt(2);
end
