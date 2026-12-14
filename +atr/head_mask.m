function head = head_mask(I1, I2, options)
%HEAD_MASK Head mask of an MP2RAGE (or Sa2RAGE) series from the signal power of its two images.
%   head = atr.head_mask(I1, I2) returns true where sqrt(|I1|^2 + |I2|^2) exceeds 4 times the median of the
%   background, taken as the voxels below the 30th percentile of the power.
%   head = atr.head_mask(I1, I2, 'Factor', f, 'Percentile', p) changes the two constants.
%
%   Example
%     head = atr.head_mask(I1, I2);
%
%   See also atr.r1_map.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    I1 {mustBeNumeric}
    I2 {mustBeNumeric}
    options.Factor (1, 1) double     = 4
    options.Percentile (1, 1) double = 30
end

% --- signal power of the pair ---
power = sqrt(abs(I1) .^ 2 + abs(I2) .^ 2);

% --- background level: median of the weakest voxels ---
background = median(power(power < prctile(power(:), options.Percentile)));

% --- head: clearly above the background ---
head = power > options.Factor * background;
end
