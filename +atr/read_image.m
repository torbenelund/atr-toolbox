function [img, info] = read_image(file, opts)
%READ_IMAGE Read a NIfTI image (.nii or .nii.gz) with its header scaling applied.
%   [img, info] = atr.read_image(file) returns scl_slope * data + scl_inter as double, and the niftiinfo header.
%   SPM's tissue maps (c1-c3) are uint8 with slope 1/255, so they must be read with the scaling.
%   [img, info] = atr.read_image(file, 'Class', 'single') returns single instead of double.
%   [img, info] = atr.read_image({realFile, imagFile}) returns the complex image of a real/imaginary pair.
%
%   Example
%     c1 = atr.read_image('sub-01_ses-1_acq-A900_label-GM_probseg.nii.gz');
%
%   See also atr.write_image.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    file
    opts.Class (1, :) char {mustBeMember(opts.Class, {'double', 'single'})} = 'double'
end

% --- a real/imaginary pair: read both and combine ---
if iscell(file)
    [re, info] = atr.read_image(file{1}, 'Class', opts.Class);
    im         = atr.read_image(file{2}, 'Class', opts.Class);
    img        = complex(re, im);
    return
end

% --- one image, converted to the requested class ---
info = niftiinfo(file);
img  = cast(niftiread(info), opts.Class);

% --- header scaling, only when it is not the identity ---
slope = info.MultiplicativeScaling;
if slope ~= 0 && isfinite(slope) && (slope ~= 1 || info.AdditiveOffset ~= 0)
    img = img * slope + info.AdditiveOffset;
end
end
