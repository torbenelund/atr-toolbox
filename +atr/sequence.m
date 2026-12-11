function seq = sequence(source, opts)
%SEQUENCE Sequence parameters of an MP2RAGE (or Sa2RAGE) series, as used by atr.signal.
%   seq = atr.sequence(sidecarFiles) reads the BIDS JSON sidecars of the two inversion images (a 1 x 2 cell of
%   file names, or one file name ending in _inv-1_... whose _inv-2_ partner is found automatically).
%   seq = atr.sequence(params) builds the same struct from a struct with the fields TR, TI, FA, ES and nPart
%   (or the BIDS-style fields below), e.g. for data without sidecars.
%
%   Output struct seq
%     TR     repetition time of the preparation module [s]      (BIDS RepetitionTimePreparation)
%     TI     [TI1 TI2] inversion times [s]                      (BIDS InversionTime of inv-1 and inv-2)
%     FA     [FA1 FA2] nominal flip angles [deg]                (BIDS FlipAngle of inv-1 and inv-2)
%     ES     echo spacing, time between readout pulses [s]     (BIDS RepetitionTimeExcitation)
%     nPart  [nBefore nAfter] readout pulses before and after the k-space centre of the partition direction
%            (AcquisitionMatrix(3) and PartialFourier along the partitions)
%
%   Example
%     seq = atr.sequence({'sub-01_ses-1_acq-A900_inv-1_MP2RAGE.json', 'sub-01_ses-1_acq-A900_inv-2_MP2RAGE.json'});
%     S = atr.signal(seq, 0.2:0.01:3);
%
%   See also atr.signal, atr.lut.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    source
    opts.PartialFourier double = []       % override the partial-Fourier factor of the partition direction
end

% --- a struct given by hand: only check and complete it ---
if isstruct(source)
    seq = from_struct(source);
    return
end

% --- sidecar files: find the inv-2 partner if only inv-1 is given ---
files = cellstr(source);
if isscalar(files)
    files{2} = strrep(files{1}, '_inv-1_', '_inv-2_');
end
s1 = jsondecode(fileread(files{1}));
s2 = jsondecode(fileread(files{2}));

% --- timing; the ms round trip matches the stored maps of the papers to the last bit ---
seq.TR = s1.RepetitionTimePreparation;
seq.TI = (1e3 * [s1.InversionTime, s2.InversionTime]) / 1e3;
seq.FA = [s1.FlipAngle, s2.FlipAngle];
seq.ES = (1e3 * s1.RepetitionTimeExcitation) / 1e3;

% --- readout pulses before and after the k-space centre (partition direction) ---
pf = opts.PartialFourier;
if isempty(pf)
    pf = partial_fourier(s1);
end
seq.nPart = s1.AcquisitionMatrix(3) * [pf - 0.5, 0.5];
end

function seq = from_struct(p)
% Accept the short field names or the BIDS names.
names = {'TR', 'RepetitionTimePreparation'; 'TI', 'InversionTime'; 'FA', 'FlipAngle'; 'ES', 'RepetitionTimeExcitation'};
for k = 1:size(names, 1)
    % take the short name if present, else the BIDS name
    if isfield(p, names{k, 1})
        seq.(names{k, 1}) = p.(names{k, 1})(:)';
    elseif isfield(p, names{k, 2})
        seq.(names{k, 1}) = p.(names{k, 2})(:)';
    else
        error('atr:sequence', 'Missing field %s (or %s).', names{k, 1}, names{k, 2});
    end
end
% nPart directly, or from the matrix and the partial-Fourier factor
if isfield(p, 'nPart')
    seq.nPart = p.nPart(:)';
else
    seq.nPart = p.AcquisitionMatrix(3) * [partial_fourier(p) - 0.5, 0.5];
end
end

function pf = partial_fourier(s)
% Partial-Fourier factor of the partition direction (1 if the sidecar has none).
pf = 1;
if isfield(s, 'PartialFourier')
    pf = s.PartialFourier;
end
% only a partition-direction factor changes the timing of the k-space centre
if isfield(s, 'PartialFourierDirection') && ~strcmpi(s.PartialFourierDirection, 'partition')
    pf = 1;
end
end
