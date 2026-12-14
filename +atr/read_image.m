function [imageData, info] = read_image(file, options)
%READ_IMAGE Read a NIfTI image (.nii or .nii.gz) with its header scaling applied.
%   [imageData, info] = atr.read_image(file) returns scl_slope * data + scl_inter as double, and the niftiinfo header.
%   SPM's tissue maps (c1-c3) are uint8 with slope 1/255, so they must be read with the scaling.
%   [imageData, info] = atr.read_image(file, 'Class', 'single') returns single instead of double.
%   [imageData, info] = atr.read_image({realFile, imagFile}) returns the complex image of a real/imaginary pair.
%
%   Example
%     imageData = atr.read_image('sub-01_ses-1_acq-A900_label-GM_probseg.nii.gz');
%
%   See also atr.write_image.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    file
    options.Class (1, :) char {mustBeMember(options.Class, {'double', 'single'})} = 'double'
end

% --- a real/imaginary pair: read both and combine ---
if iscell(file)
    [realPart, info] = atr.read_image(file{1}, 'Class', options.Class);
    imaginaryPart    = atr.read_image(file{2}, 'Class', options.Class);
    imageData        = complex(realPart, imaginaryPart);
    return
end

% --- one image, converted to the requested class ---
info      = niftiinfo(file);
imageData = cast(niftiread(info), options.Class);

% --- header scaling, only when it is not the identity ---
slope = info.MultiplicativeScaling;
if slope ~= 0 && isfinite(slope) && (slope ~= 1 || info.AdditiveOffset ~= 0)
    imageData = imageData * slope + info.AdditiveOffset;
end
end
