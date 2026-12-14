function [uni, dsr, atrValue] = contrasts(I1, I2, options)
%CONTRASTS UNI, DSR and ATR of the two MP2RAGE inversion images.
%   [uni, dsr, atrValue] = atr.contrasts(I1, I2) takes the complex (or real, signed) images of the first and second
%   inversion and returns
%     uni = Re(conj(I1) I2) / (|I1|^2 + |I2|^2)                     in [-1/2, 1/2]
%     dsr = (|I1| - |I2|) / (2 (|I1| + |I2|))                        in [-1/2, 1/2]
%     atr = atan2(2 Re(conj(I1) I2), |I2|^2 - |I1|^2) / (2 pi)       in (-1/2, 1/2]  (arctan-ratio contrast)
%   Voxels with |I1| = |I2| = 0 give uni = dsr = 0.
%
%   [uni, dsr, atrValue] = atr.contrasts(I1, I2, 'ScannerUNI', U) computes the same from the magnitude images
%   and the scanner's UNI image instead of complex data: Re(conj(I1) I2) = uni (|I1|^2 + |I2|^2). U is converted
%   with 'UNIRange' (default [0 4095], the Siemens integer range, which maps to uni = -1/2 ... 1/2).
%
%   Example
%     [uni, dsr, atrValue] = atr.contrasts(complex(re1, im1), complex(re2, im2));
%     [~, ~, atrValue] = atr.contrasts(I1, I2, 'ScannerUNI', uniImage);
%
%   See also atr.lookup_table, atr.lookup.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    I1 {mustBeNumeric}
    I2 {mustBeNumeric}
    options.ScannerUNI {mustBeNumeric} = []
    options.UNIRange (1, 2) double     = [0 4095]
end

% --- magnitudes and their power sum ---
mag1     = abs(I1);
mag2     = abs(I2);
powerSum = mag1 .^ 2 + mag2 .^ 2;

% --- cross term Re(conj(I1) I2): from complex data, or from the scanner's UNI ---
if isempty(options.ScannerUNI)
    crossTerm = real(conj(I1) .* I2);
else
    % scanner UNI in [UNIRange] -> uni in [-1/2, 1/2], then back to the cross term
    uniScanner = (double(options.ScannerUNI) - options.UNIRange(1)) / diff(options.UNIRange) - 0.5;
    crossTerm  = uniScanner .* powerSum;
end

% --- the three contrasts ---
uni      = crossTerm ./ powerSum;
dsr      = (mag1 - mag2) ./ (2 * (mag1 + mag2));
atrValue = atan2(2 * crossTerm, mag2 .^ 2 - mag1 .^ 2) / (2 * pi);

% --- no signal: define UNI and DSR as 0 instead of NaN ---
uni(powerSum == 0) = 0;
dsr(powerSum == 0) = 0;
end
