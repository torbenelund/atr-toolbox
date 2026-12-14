function [R1Filtered, noise] = nlm_filter(R1, gmProbability, wmProbability, options)
%NLM_FILTER Non-local means filter of an R1 map with a noise map from the grey and white matter cores.
%   R1Filtered = atr.nlm_filter(R1, gmProbability, wmProbability) filters the R1 map (3-D) with a sigma-normalised NLM
%   filter (patch 3^3, search window 5^3). The noise map is linear in R1 between the noise of the GM and WM cores
%   (gmProbability or wmProbability > 0.95, noise from first differences of neighbouring voxels), limited to [0.5 min, 2
%   max] of the two, and scaled by 'Kappa'.
%   For each neighbour j: D = patch mean of (R_i - R_j)^2 / (S_i^2 + S_j^2), w = exp(-max(D - 1, 0) / h^2), and
%   R1Filtered = (R1 + sum w R_j) / (1 + sum w). The centre weight is 1, so Kappa -> 0 returns R1 unfiltered.
%   [R1Filtered, noise] = atr.nlm_filter(...) also returns the noise estimate: sigma [GM WM], R1ref [GM WM] and the map
%   S.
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
%     R1Filtered = atr.nlm_filter(R1, atr.read_image('c1.nii'), atr.read_image('c2.nii'), 'Kappa', 0.6, 'Head', head);
%
%   See also atr.nlm_match, atr.segment_r1.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    R1 (:, :, :) {mustBeNumeric}
    gmProbability (:, :, :) {mustBeNumeric}
    wmProbability (:, :, :) {mustBeNumeric}
    options.Kappa (1, 1) double {mustBeNonnegative}                            = 1
    options.Head logical    = true(0)
    options.H (1, 1) double = 0.15
    options.SearchRadius (1, 1) double {mustBeInteger, mustBePositive}         = 2
    options.CoreThreshold (1, 1) double                                        = 0.95
    options.Backend (1, :) char {mustBeMember(options.Backend, {'cpu', 'metal'})} = 'cpu'
end

% --- voxels that are filtered and used as neighbours ---
R1   = single(R1);
head = options.Head;
if isempty(head)
    head = true(size(R1));
end
use = head & isfinite(R1);

% --- noise map, linear in R1 between the GM and WM cores ---
[noiseSD, sigma, R1Reference] = noise_map(R1, gmProbability, wmProbability, options.CoreThreshold);
noise             = struct('sigma', sigma, 'R1ref', R1Reference, 'S', noiseSD);
if options.Kappa == 0
    R1Filtered = R1;                                             % kappa 0: no filtering
    return
end

% --- filter input: excluded voxels are 0 with a huge noise level ---
RMasked       = R1;
RMasked(~use) = 0;
SScaled       = single(options.Kappa * noiseSD);
SScaled(~use) = 1e3;

% --- the filter on the CPU or the Apple GPU ---
if strcmp(options.Backend, 'metal')
    R1Filtered = nlm_c1_metal(RMasked, SScaled, options.H, options.SearchRadius, uint8(use));
else
    R1Filtered = nlm_cpu(RMasked, SScaled, options.H, options.SearchRadius, use);
end
R1Filtered(~head) = R1(~head);                                   % outside the head: unchanged
end

function output = nlm_cpu(R1, noiseSD, filterStrength, searchRadius, mask)
% Sigma-normalised NLM with centre weight 1 (CPU reference, single precision).
volumeSize  = size(R1);
padWidth    = searchRadius + 1;
R1Padded    = padarray(R1, [padWidth padWidth padWidth], 'replicate');
noisePadded = padarray(noiseSD, [padWidth padWidth padWidth], 'replicate');
maskPadded  = padarray(single(mask), [padWidth padWidth padWidth], 'replicate');
box         = ones(3, 3, 3, 'single') / 27;                    % patch 3^3
num         = R1;                                               % centre weight 1
denominator = ones(volumeSize, 'single');
inner       = {padWidth + 1:volumeSize(1) + padWidth, padWidth + 1:volumeSize(2) + padWidth, ...
    padWidth + 1:volumeSize(3) + padWidth};
% --- one shift of the search window at a time ---
for dz = -searchRadius:searchRadius
    for dy = -searchRadius:searchRadius
        for dx = -searchRadius:searchRadius
            if dx == 0 && dy == 0 && dz == 0
                continue
            end
            R1Shifted    = circshift(R1Padded, [-dx -dy -dz]);
            noiseShifted = circshift(noisePadded, [-dx -dy -dz]);
            maskShifted  = circshift(maskPadded, [-dx -dy -dz]);
            % patch distance, normalised by the noise of both voxels
            distance    = convn((R1Padded - R1Shifted) .^ 2 ./ (noisePadded .^ 2 + noiseShifted .^ 2), box, 'same');
            weight      = exp(-max(distance(inner{:}) - 1, 0) / filterStrength ^ 2) .* maskShifted(inner{:});
            num         = num + weight .* R1Shifted(inner{:});
            denominator = denominator + weight;
        end
    end
end
output = num ./ denominator;
end

function [noiseSD, sigma, R1Reference] = noise_map(R1, gmProbability, wmProbability, coreThreshold)
% Noise and median R1 of the GM and WM cores, and the noise map linear in (median-filtered) R1.
sigma       = zeros(1, 2);
R1Reference = zeros(1, 2);
cores       = {gmProbability > coreThreshold, wmProbability > coreThreshold};
for iTissue = 1:2
    sigma(iTissue)       = first_difference_noise(R1, cores{iTissue});
    R1Reference(iTissue) = median(R1(cores{iTissue}));
end
noiseSD = sigma(1) + (sigma(2) - sigma(1)) * (medfilt3(R1) - R1Reference(1)) / (R1Reference(2) - R1Reference(1));
noiseSD = min(max(noiseSD, 0.5 * min(sigma)), 2 * max(sigma));
end

function sigma = first_difference_noise(R1, mask)
% Robust SD of the differences of neighbouring voxels in the mask (three axes), divided by sqrt(2).
differences = [];
for ax = 1:3
    shift       = [0 0 0];
    shift(ax)   = 1;
    both        = mask & circshift(mask, shift);
    difference  = R1 - circshift(R1, shift);
    differences = [differences; difference(both)]; %#ok<AGROW> three axes
end
sigma = 1.4826 * median(abs(differences - median(differences))) / sqrt(2);
end
