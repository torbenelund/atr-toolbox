function S = signal(seq, R1, opts)
%SIGNAL Closed-form signals of the two inversion images of MP2RAGE (Marques et al. 2010).
%   S = atr.signal(seq, R1) returns the signed signals S = [S1 S2] (numel(R1) x 2, M0 = 1) of the sequence seq
%   (atr.sequence) for a vector of R1 values [1/s], with inversion efficiency 0.96 and B1+ = 1.
%   S = atr.signal(seq, R1, 'B1', b1, 'Eta', eta) scales the flip angles by the relative B1+ b1 and uses the
%   inversion efficiency eta (scalar, or one value per R1). Eta = -cos(b1 pi/2) gives the Sa2RAGE signals
%   (saturation instead of inversion).
%
%   Example
%     seq = atr.sequence(struct('TR', 5, 'TI', [0.5 1.9], 'FA', [3 5], 'ES', 7.26e-3, 'nPart', [48 96]));
%     S = atr.signal(seq, 0.02:0.01:5);
%
%   See also atr.sequence, atr.contrasts, atr.lut.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    seq (1, 1) struct
    R1 {mustBeNumeric}
    opts.B1  = 1                % relative B1+: scalar, or one value per R1
    opts.Eta = 0.96            % inversion efficiency: scalar, or one value per R1
end

% --- inputs as columns; flip angles scaled by B1+ ---
T1      = 1 ./ R1(:);
eta     = opts.Eta(:);
nBefore = seq.nPart(1);
nAfter  = seq.nPart(2);
nTotal  = nBefore + nAfter;
alpha   = opts.B1(:) * seq.FA(:)' * pi / 180;          % 1 x 2, or numel(R1) x 2

% --- relaxation over one echo spacing and over the three gaps of the cycle ---
E1    = exp(-seq.ES ./ T1);
TD    = [seq.TI(1) - nBefore * seq.ES, seq.TI(2) - seq.TI(1) - nTotal * seq.ES, seq.TR - seq.TI(2) - nAfter * seq.ES];
ETD   = exp(-TD ./ T1);                               % numel(R1) x 3
cosE1 = cos(alpha) .* E1;                           % numel(R1) x 2

% --- steady-state Mz before the inversion: through both readout trains and gaps ---
numerator = 1 - ETD(:, 1);
for k = 1:2
    numerator = numerator .* cosE1(:, k) .^ nTotal + (1 - E1) .* (1 - cosE1(:, k) .^ nTotal) ./ (1 - cosE1(:, k));
    numerator = numerator .* ETD(:, k + 1) + (1 - ETD(:, k + 1));
end
MzSteadyState = numerator ./ (1 + eta .* (cosE1(:, 1) .* cosE1(:, 2)) .^ nTotal .* prod(ETD, 2));

% --- first image: inversion, recovery to the first train, pulses up to the k-space centre ---
Mz = (-eta .* MzSteadyState .* ETD(:, 1) + (1 - ETD(:, 1))) .* cosE1(:, 1) .^ nBefore ...
    + (1 - E1) .* (1 - cosE1(:, 1) .^ nBefore) ./ (1 - cosE1(:, 1));
S       = zeros(numel(T1), 2);
S(:, 1) = sin(alpha(:, 1)) .* Mz;

% --- second image: rest of the first train, the gap, then the second train up to its centre ---
Mz = Mz .* cosE1(:, 1) .^ nAfter + (1 - E1) .* (1 - cosE1(:, 1) .^ nAfter) ./ (1 - cosE1(:, 1));
Mz = (Mz .* ETD(:, 2) + (1 - ETD(:, 2))) .* cosE1(:, 2) .^ nBefore ...
    + (1 - E1) .* (1 - cosE1(:, 2) .^ nBefore) ./ (1 - cosE1(:, 2));
S(:, 2) = sin(alpha(:, 2)) .* Mz;
end
