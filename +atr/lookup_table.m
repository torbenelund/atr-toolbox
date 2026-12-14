function lookupTable = lookup_table(signals, R1)
%LUT Look-up table of UNI, DSR and ATR versus R1, with the branches used by atr.lookup.
%   lookupTable = atr.lookup_table(signals, R1) takes the model signals = [S1 S2] (numel(R1) x 2, from atr.signal) on an
%   R1 grid and returns a struct with
%     R1Vector, UNI, DSR, ATRVector    the contrasts on the R1 grid (columns)
%     ATRUnwrapped, ATRValid           the unwrapped ATR and its monotonic segment containing R1 = 1 s^-1
%     ATRValidR1Range, ATRFoldR1       the R1 range of that segment and the R1 of the ATR turning points
%     uniU, uniR, UNIbranchR1          the monotonic UNI branch containing R1 = 1 s^-1 (sorted by UNI) and its R1 range
%
%   Example
%     R1 = (0.02:0.0005:5)';
%     lookupTable = atr.lookup_table(atr.signal(sequence, R1), R1);
%     plot(lookupTable.R1Vector, lookupTable.ATRUnwrapped)
%
%   See also atr.signal, atr.lookup.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    signals (:, 2) double
    R1 (:, 1) double
end

% --- contrasts of the model signals ---
[lookupTable.UNI, lookupTable.DSR, lookupTable.ATRVector] = atr.contrasts(signals(:, 1), signals(:, 2));
lookupTable.R1Vector                  = R1;

% --- ATR is an angle: unwrap it along R1 and find where it turns ---
lookupTable.ATRUnwrapped = unwrap(2 * pi * lookupTable.ATRVector) / (2 * pi);
direction              = sign(diff(lookupTable.ATRUnwrapped));
direction(direction == 0) = 1;                                       % flat steps count as rising
turns = find(diff(direction) ~= 0) + 1;

% --- keep the monotonic ATR segment that contains R1 = 1 s^-1 ---
edges           = [1; turns(:); numel(R1)];
[~, iReference] = min(abs(R1 - 1));
segment         = find(edges(1:end - 1) <= iReference, 1, 'last');
lookupTable.ATRValid = false(size(R1));
lookupTable.ATRValid(edges(segment):edges(segment + 1)) = true;
lookupTable.ATRValidR1Range = R1(edges(segment:segment + 1))';
lookupTable.ATRFoldR1       = R1(turns);

% --- UNI: the monotonic branch around R1 = 1 s^-1, between two folds ---
slopeSign = sign(diff(lookupTable.UNI));
slopeSign(slopeSign == 0) = 1;
breaks = [0; find(slopeSign(2:end) ~= slopeSign(1:end - 1)); numel(slopeSign)] + 1;
branch = find(breaks(1:end - 1) <= iReference & iReference <= breaks(2:end), 1);
range  = breaks(branch):breaks(branch + 1);

% --- the branch sorted by UNI, ready for interp1 ---
[lookupTable.uniU, order] = sort(lookupTable.UNI(range));
lookupTable.uniR          = R1(range(order));
lookupTable.UNIbranchR1   = R1(range([1 end]))';
end
