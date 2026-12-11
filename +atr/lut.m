function L = lut(S, R1)
%LUT Look-up table of UNI, DSR and ATR versus R1, with the branches used by atr.lookup.
%   L = atr.lut(S, R1) takes the model signals S = [S1 S2] (numel(R1) x 2, from atr.signal) on an R1 grid and
%   returns a struct with
%     R1Vector, UNI, DSR, ATRVector    the contrasts on the R1 grid (columns)
%     ATRUnwrapped, ATRValid           the unwrapped ATR and its monotonic segment containing R1 = 1 s^-1
%     ATRValidR1Range, ATRFoldR1       the R1 range of that segment and the R1 of the ATR turning points
%     uniU, uniR, UNIbranchR1          the monotonic UNI branch containing R1 = 1 s^-1 (sorted by UNI) and its R1 range
%
%   Example
%     R1Grid = (0.02:0.0005:5)';
%     L = atr.lut(atr.signal(seq, R1Grid), R1Grid);
%     plot(L.R1Vector, L.ATRUnwrapped)
%
%   See also atr.signal, atr.lookup.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    S (:, 2) double
    R1 (:, 1) double
end

% --- contrasts of the model signals ---
[L.UNI, L.DSR, L.ATRVector] = atr.contrasts(S(:, 1), S(:, 2));
L.R1Vector                  = R1;

% --- ATR is an angle: unwrap it along R1 and find where it turns ---
L.ATRUnwrapped = unwrap(2 * pi * L.ATRVector) / (2 * pi);
d              = sign(diff(L.ATRUnwrapped));
d(d == 0) = 1;                                       % flat steps count as rising
turns = find(diff(d) ~= 0) + 1;

% --- keep the monotonic ATR segment that contains R1 = 1 s^-1 ---
edges      = [1; turns(:); numel(R1)];
[~, iRef]  = min(abs(R1 - 1));
segment    = find(edges(1:end - 1) <= iRef, 1, 'last');
L.ATRValid = false(size(R1));
L.ATRValid(edges(segment):edges(segment + 1)) = true;
L.ATRValidR1Range = R1(edges(segment:segment + 1))';
L.ATRFoldR1       = R1(turns);

% --- UNI: the monotonic branch around R1 = 1 s^-1, between two folds ---
s = sign(diff(L.UNI));
s(s == 0) = 1;
breaks = [0; find(s(2:end) ~= s(1:end - 1)); numel(s)] + 1;
branch = find(breaks(1:end - 1) <= iRef & iRef <= breaks(2:end), 1);
range  = breaks(branch):breaks(branch + 1);

% --- the branch sorted by UNI, ready for interp1 ---
[L.uniU, order] = sort(L.UNI(range));
L.uniR          = R1(range(order));
L.UNIbranchR1   = R1(range([1 end]))';
end
