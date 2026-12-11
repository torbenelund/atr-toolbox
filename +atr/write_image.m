function write_image(file, img, ref, opts)
%WRITE_IMAGE Write a map as float32 NIfTI with the geometry of a reference image.
%   atr.write_image(file, img, ref) writes img (single precision, no scaling) to file with the voxel-to-world
%   matrix and voxel size of ref (a niftiinfo struct or a file name). A name ending in .nii.gz is compressed.
%   atr.write_image(file, img, ref, 'Description', text) sets the header description (at most 80 characters).
%
%   Example
%     atr.write_image('sub-01_ses-1_acq-A900_desc-ATR1D_R1map.nii.gz', R1, info);
%
%   See also atr.read_image.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    file (1, :) char
    img {mustBeNumeric}
    ref
    opts.Description (1, :) char = ''
end

% --- header of the reference, changed to float32 without scaling ---
if ~isstruct(ref)
    ref = niftiinfo(ref);
end
out                       = ref;
out.Datatype              = 'single';
out.BitsPerPixel          = 32;
out.MultiplicativeScaling = 1;
out.AdditiveOffset        = 0;
out.Description           = opts.Description;

% --- output folder ---
folder = fileparts(file);
if ~isempty(folder) && ~exist(folder, 'dir')
    mkdir(folder);
end

% --- niftiwrite wants the name without extension; .gz decides the compression ---
compressed = endsWith(file, '.nii.gz');
base       = regexprep(file, '\.nii(\.gz)?$', '');
niftiwrite(single(img), base, out, 'Compressed', compressed);
end
