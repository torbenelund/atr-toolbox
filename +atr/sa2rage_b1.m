function [B1, head, curve] = sa2rage_b1(I1, I2, sequence, options)
%SA2RAGE_B1 Relative B1+ map from a Sa2RAGE acquisition (MP2RAGE sequence with saturation instead of inversion).
%   [B1, head, curve] = atr.sa2rage_b1(I1, I2, sequence) converts UNI = Re(conj(I1) I2) / (|I1|^2 + |I2|^2) of the two
%   Sa2RAGE images (complex, or magnitude with 'ScannerUNI') to B1+ with a curve from the closed-form signal model:
%   saturation efficiency -cos(B1+ pi/2), flip angles scaled by B1+, T1 = 1 s (the curve depends little on T1),
%   sequence parameters (atr.sequence). The monotonic part of the curve around B1+ = 1 is used.
%   B1 is 0 outside the head mask (atr.head_mask), which is returned as head. curve holds the curve that was used.
%
%   Options
%     'Curve'       'uni' (default): match UNI, which the scanner's MP2RAGE sequence writes, so complex data are not
%                   needed; 'ratio': Re(S1)/Re(S2), as in the earlier Sa2RAGE look-up of Marques' scripts
%     'ScannerUNI'  scanner UNI image (I1, I2 are then the magnitude images), see atr.contrasts
%     'T1'          T1 of the curve [s] (default 1)
%     'B1Grid'      B1+ grid of the curve (default (0.005:0.005:2.5)')
%
%   Example
%     sequence = atr.sequence('sub-01_ses-1_flip-1_inv-1_TB1SRGE.json');
%     B1 = atr.sa2rage_b1(I1, I2, sequence);
%
%   See also atr.b1_to_target, atr.signal.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    I1 {mustBeNumeric}
    I2 {mustBeNumeric}
    sequence (1, 1) struct
    options.Curve (1, :) char {mustBeMember(options.Curve, {'uni', 'ratio'})} = 'uni'
    options.ScannerUNI {mustBeNumeric} = []
    options.T1 (1, 1) double           = 1
    options.B1Grid (:, 1) double       = (0.005:0.005:2.5)'
end

% --- model signals on the B1+ grid: saturation (eta = -cos(B1 pi/2)) and scaled flip angles ---
B1Grid  = options.B1Grid;
signals = atr.signal(sequence, ones(size(B1Grid)) / options.T1, 'B1', B1Grid, 'Eta', -cos(B1Grid * pi / 2));
if strcmp(options.Curve, 'ratio')
    model = real(signals(:, 1)) ./ real(signals(:, 2));
else
    model = atr.contrasts(signals(:, 1), signals(:, 2));
end

% --- monotonic part of the curve around B1+ = 1 ---
slopeSign = sign(diff(model));
% flat steps take the first direction
slopeSign(slopeSign == 0) = slopeSign(find(slopeSign, 1));
breaks          = [0; find(slopeSign(2:end) ~= slopeSign(1:end - 1)); numel(slopeSign)] + 1;
[~, iReference] = min(abs(B1Grid - 1));
segment         = find(breaks(1:end - 1) <= iReference & iReference <= breaks(2:end), 1);
k               = breaks(segment):breaks(segment + 1);

% --- sorted by the curve value, ready for interp1 ---
[curveSorted, order] = sort(model(k));
B1Sorted             = B1Grid(k(order));
curve                = struct('B1', B1Sorted, 'curve', curveSorted, 'curveType', options.Curve, 'T1average', ...
    options.T1, ...
    'B1range', [B1Sorted(1) B1Sorted(end)]);

% --- UNI of the data (complex, or from the scanner's UNI) and the head mask ---
uni  = atr.contrasts(I1, I2, 'ScannerUNI', options.ScannerUNI);
head = atr.head_mask(I1, I2);

% --- B1+ by linear interpolation, clamped to the curve; zero outside the head ---
B1        = interp1(curveSorted, B1Sorted, min(max(uni, curveSorted(1)), curveSorted(end)), 'linear');
B1(~head) = 0;
end
