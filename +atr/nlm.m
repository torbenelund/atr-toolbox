classdef nlm
%NLM Non-local means filtering of R1 maps with a tissue-based noise map, and noise matching between resolutions.
%   atr.nlm.denoise                 sigma-normalised NLM filter (centre weight 1) on the CPU or the Apple GPU
%   atr.nlm.match_kappa             the filter strength kappa that gives a map a chosen noise level in white matter
%   atr.nlm.first_difference_noise  noise of a map from the differences of neighbouring voxels
%   atr.nlm.robust_sd               robust standard deviation, 1.4826 x the median absolute deviation
%   help atr.nlm.<name> gives the details of each.
%
%   Example
%     kappa      = atr.nlm.match_kappa(R1, gmProbability, wmProbability, targetSD, 'Head', head);
%     R1Filtered = atr.nlm.denoise(R1, gmProbability, wmProbability, 'Kappa', kappa, 'Head', head);
%
%   See also atr.tissue.segment, atr.run_bids.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function [R1Filtered, noise] = denoise(R1, gmProbability, wmProbability, options)
        %DENOISE Non-local means filter of an R1 map with a noise map from the grey and white matter cores.
        %   R1Filtered = atr.nlm.denoise(R1, gmProbability, wmProbability)
        %   [R1Filtered, noise] = atr.nlm.denoise(..., Name, Value)
        %
        %   A sigma-normalised NLM filter (patch 3^3, search window 5^3). The noise map is linear in R1 between the
        %   noise of the GM and WM cores (noise from first differences of neighbouring voxels), limited to
        %   [0.5 min, 2 max] of the two, and scaled by 'Kappa'. For each neighbour j:
        %   D = patch mean of (R_i - R_j)^2 / (S_i^2 + S_j^2), w = exp(-max(D - 1, 0) / h^2), and
        %   R1Filtered = (R1 + sum w R_j) / (1 + sum w). The centre weight is 1, so Kappa -> 0 returns R1 unfiltered.
        %
        %   Inputs
        %     R1               3-D array, the R1 map [1/s]
        %     gmProbability    3-D array, the size of R1: GM probability (e.g. from atr.tissue.segment)
        %     wmProbability    3-D array, the size of R1: WM probability
        %
        %   Options
        %     'Kappa'          scale of the noise map, i.e. the filter strength (default 1); see atr.nlm.match_kappa
        %     'Head'           3-D logical array, the voxels to filter (default: all); voxels outside it, and non-finite
        %                      voxels, keep their value and are no neighbours
        %     'H'              NLM parameter h (default 0.15)
        %     'SearchRadius'   half width of the search window in voxels (default 2, i.e. 5^3)
        %     'CoreThreshold'  tissue probability of the GM and WM cores (default 0.95)
        %     'Backend'        'cpu' (default, the reference) or 'metal' (Apple GPU, metal/nlm_c1_metal; differs from
        %                      the CPU by single-precision rounding only)
        %
        %   Outputs
        %     R1Filtered       3-D single array, the size of R1: the filtered R1 map [1/s]
        %     noise            struct of the noise estimate: .sigma (1 x 2, noise of the GM and WM cores [1/s]), .R1ref
        %                      (1 x 2, their median R1 [1/s]), .S (3-D array, the noise map before scaling by Kappa)
        %
        %   Example
        %     R1Filtered = atr.nlm.denoise(R1, atr.io.read_image('c1.nii'), atr.io.read_image('c2.nii'), ...
        %         'Kappa', 0.6, 'Head', head);
        %
        %   See also atr.nlm.match_kappa, atr.tissue.segment.

        arguments
            R1 (:, :, :) {mustBeNumeric}
            gmProbability (:, :, :) {mustBeNumeric}
            wmProbability (:, :, :) {mustBeNumeric}
            options.Kappa (1, 1) double {mustBeNonnegative}                               = 1
            options.Head logical                                                          = true(0)
            options.H (1, 1) double                                                       = 0.15
            options.SearchRadius (1, 1) double {mustBeInteger, mustBePositive}            = 2
            options.CoreThreshold (1, 1) double                                           = 0.95
            options.Backend (1, :) char {mustBeMember(options.Backend, {'cpu', 'metal'})} = 'cpu'
        end

        % --- voxels that are filtered and used as neighbours ---
        R1   = single(R1);
        head = options.Head;
        if isempty(head)
            head = true(size(R1));
        end
        inUse = head & isfinite(R1);

        % --- noise map, linear in R1 between the GM and WM cores ---
        [noiseSD, sigma, R1Reference] = noise_map(R1, gmProbability, wmProbability, options.CoreThreshold);
        noise = struct('sigma', sigma, 'R1ref', R1Reference, 'S', noiseSD);

        % --- kappa 0: no filtering ---
        if options.Kappa == 0
            R1Filtered = R1;
            return
        end

        % --- filter input: excluded voxels are 0 with a huge noise level ---
        R1Masked           = R1;
        R1Masked(~inUse)   = 0;
        noiseScaled        = single(options.Kappa * noiseSD);
        noiseScaled(~inUse) = 1e3;

        % --- the filter on the CPU or the Apple GPU ---
        if strcmp(options.Backend, 'metal')
            R1Filtered = nlm_c1_metal(R1Masked, noiseScaled, options.H, options.SearchRadius, uint8(inUse));
        else
            R1Filtered = nlm_cpu(R1Masked, noiseScaled, options.H, options.SearchRadius, inUse);
        end

        % --- voxels outside the head, and non-finite ones, keep their value ---
        R1Filtered(~inUse) = R1(~inUse);
        end

        function [kappa, sdWM, kappas] = match_kappa(R1, gmProbability, wmProbability, targetSD, options)
        %MATCH_KAPPA NLM strength that gives an R1 map a chosen noise level in white matter.
        %   kappa = atr.nlm.match_kappa(R1, gmProbability, wmProbability, targetSD)
        %   [kappa, sdWM, kappas] = atr.nlm.match_kappa(..., Name, Value)
        %
        %   The map is filtered with atr.nlm.denoise at every kappa of 'Kappas'; after each, the robust SD
        %   (atr.nlm.robust_sd) of R1 in the WM core is measured, and the kappa at which it equals targetSD is
        %   interpolated linearly. Use it to give a high-resolution map the noise level of a lower-resolution one.
        %
        %   Inputs
        %     R1               3-D array, the R1 map [1/s]
        %     gmProbability    3-D array, the size of R1: GM probability
        %     wmProbability    3-D array, the size of R1: WM probability (core: > 'CoreThreshold')
        %     targetSD         the wanted robust SD of R1 in the WM core [1/s], e.g. that of the reference map:
        %                      atr.nlm.robust_sd(R1At900(wmProbabilityAt900 > 0.95))
        %
        %   Options
        %     'Kappas'         kappas of the calibration (default [0 0.3:0.1:1]; 0 = unfiltered)
        %     'Head', 'H', 'SearchRadius', 'CoreThreshold', 'Backend'   passed to atr.nlm.denoise
        %
        %   Outputs
        %     kappa            the matched filter strength; NaN when targetSD lies outside the measured range (a warning
        %                      is given if the SD does not fall steadily with kappa)
        %     sdWM             1 x numel(kappas), the robust WM SD [1/s] after filtering with each kappa
        %     kappas           the kappas of the calibration
        %
        %   Example
        %     kappa = atr.nlm.match_kappa(R1, gmProbability, wmProbability, targetSD, 'Head', head, 'Backend', 'metal');
        %
        %   See also atr.nlm.denoise, atr.nlm.robust_sd.

        arguments
            R1 (:, :, :) {mustBeNumeric}
            gmProbability (:, :, :) {mustBeNumeric}
            wmProbability (:, :, :) {mustBeNumeric}
            targetSD (1, 1) double {mustBePositive}
            options.Kappas (1, :) double {mustBeNonnegative}                              = [0 0.3 0.4 0.5 0.6 0.7 ...
                0.8 0.9 1.0]
            options.Head logical                                                          = true(0)
            options.H (1, 1) double                                                       = 0.15
            options.SearchRadius (1, 1) double                                            = 2
            options.CoreThreshold (1, 1) double                                           = 0.95
            options.Backend (1, :) char {mustBeMember(options.Backend, {'cpu', 'metal'})} = 'cpu'
        end

        % --- WM core of the map ---
        wmCore = wmProbability > options.CoreThreshold;
        kappas = options.Kappas;
        sdWM   = zeros(size(kappas));

        % --- filter at each kappa and measure the robust SD in the WM core ---
        for iKappa = 1:numel(kappas)
            R1Filtered   = atr.nlm.denoise(R1, gmProbability, wmProbability, 'Kappa', kappas(iKappa), ...
                'Head', options.Head, 'H', options.H, 'SearchRadius', options.SearchRadius, ...
                'CoreThreshold', options.CoreThreshold, 'Backend', options.Backend);
            sdWM(iKappa) = atr.nlm.robust_sd(double(R1Filtered(wmCore)));
        end

        % --- the interpolation assumes that the SD falls with kappa ---
        [~, order] = sort(kappas);
        if any(diff(sdWM(order)) > 0)
            warning('atr:nlm', 'The WM SD does not fall steadily with kappa; the matched kappa may be wrong.');
        end

        % --- kappa at the target SD (repeated SD values are dropped) ---
        [sdUnique, iUnique] = unique(sdWM);
        kappa               = interp1(sdUnique, kappas(iUnique), targetSD, 'linear');
        end

        function sigma = first_difference_noise(R1, mask)
        %FIRST_DIFFERENCE_NOISE Noise of an R1 map from the differences of neighbouring voxels.
        %   sigma = atr.nlm.first_difference_noise(R1, mask)
        %
        %   Takes R1 minus R1 shifted by one voxel along each axis, where both voxels lie in the mask, and returns
        %   the robust SD (atr.nlm.robust_sd) of all these differences divided by sqrt(2). The noise map of
        %   atr.nlm.denoise uses it in the GM and WM cores. Neighbouring voxels of a filtered or interpolated map are
        %   correlated, so it then underestimates the noise.
        %
        %   Inputs
        %     R1       3-D array, the R1 map [1/s] (single or double; the differences keep its class)
        %     mask     3-D logical array, the size of R1: the voxels used (e.g. the WM core)
        %
        %   Outputs
        %     sigma    the noise estimate [1/s]
        %
        %   See also atr.nlm.robust_sd, atr.nlm.denoise.

        arguments
            R1 (:, :, :) {mustBeNumeric}
            mask (:, :, :) logical
        end
        differences = [];
        for iAxis = 1:3
            % pairs of neighbours along this axis that both lie in the mask
            shift        = [0 0 0];
            shift(iAxis) = 1;
            both         = mask & circshift(mask, shift);
            difference   = R1 - circshift(R1, shift);
            differences  = [differences; difference(both)]; %#ok<AGROW>
        end
        sigma = atr.nlm.robust_sd(differences) / sqrt(2);
        end

        function sd = robust_sd(values)
        %ROBUST_SD Robust standard deviation: 1.4826 x the median absolute deviation (MAD).
        %   sd = atr.nlm.robust_sd(values)
        %
        %   1.4826 = 1 / norminv(0.75) makes it the SD for normally distributed values, while outliers (vessels,
        %   segmentation errors) hardly change it.
        %
        %   Inputs
        %     values      vector of values (single or double)
        %
        %   Outputs
        %     sd          1.4826 * median(|values - median(values)|), in the class of values
        %
        %   Example
        %     targetSD = atr.nlm.robust_sd(R1At900(wmProbabilityAt900 > 0.95));
        %
        %   See also atr.nlm.match_kappa, mad.

        arguments
            values {mustBeNumeric}
        end

        sd = 1.4826 * median(abs(values - median(values)));
        end

    end
end

% --- local functions of denoise ---

function R1Filtered = nlm_cpu(R1, noiseSD, filterStrength, searchRadius, mask)
% Sigma-normalised NLM with centre weight 1 (CPU reference, single precision).
volumeSize  = size(R1);
padWidth    = searchRadius + 1;
R1Padded    = padarray(R1, [padWidth padWidth padWidth], 'replicate');
noisePadded = padarray(noiseSD, [padWidth padWidth padWidth], 'replicate');
maskPadded  = padarray(single(mask), [padWidth padWidth padWidth], 'replicate');
patchKernel = ones(3, 3, 3, 'single') / 27;                    % patch 3^3
numerator   = R1;                                               % centre weight 1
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

            % patch distance, normalised by the noise of both voxels, and the weight of the neighbour
            distance    = convn((R1Padded - R1Shifted) .^ 2 ./ (noisePadded .^ 2 + noiseShifted .^ 2), ...
                patchKernel, 'same');
            weight      = exp(-max(distance(inner{:}) - 1, 0) / filterStrength ^ 2) .* maskShifted(inner{:});
            numerator   = numerator + weight .* R1Shifted(inner{:});
            denominator = denominator + weight;
        end
    end
end
R1Filtered = numerator ./ denominator;
end

function [noiseSD, sigma, R1Reference] = noise_map(R1, gmProbability, wmProbability, coreThreshold)
% Noise and median R1 of the GM and WM cores, and the noise map linear in (median-filtered) R1.
sigma       = zeros(1, 2);
R1Reference = zeros(1, 2);
cores       = {gmProbability > coreThreshold, wmProbability > coreThreshold};
for iTissue = 1:2
    sigma(iTissue)       = atr.nlm.first_difference_noise(R1, cores{iTissue});
    R1Reference(iTissue) = median(R1(cores{iTissue}));
end

% linear in R1 between the two cores, limited to [0.5 min, 2 max]
noiseSD = sigma(1) + (sigma(2) - sigma(1)) * (medfilt3(R1) - R1Reference(1)) / (R1Reference(2) - R1Reference(1));
noiseSD = min(max(noiseSD, 0.5 * min(sigma)), 2 * max(sigma));
end
