function write_image(file, imageData, reference, options)
%WRITE_IMAGE Write a map as float32 NIfTI with the geometry of a reference image.
%   atr.write_image(file, imageData, reference) writes imageData (single precision, no scaling) to file with the
%   voxel-to-world matrix and voxel size of reference (a niftiinfo struct or a file name). A name ending in .nii.gz is
%   compressed. atr.write_image(file, imageData, reference, 'Description', text) sets the header description (at most 80
%   characters).
%
%   Example
%     atr.write_image('sub-01_ses-1_acq-A900_desc-ATR1D_R1map.nii.gz', imageData, reference);
%
%   See also atr.read_image.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    file (1, :) char
    imageData {mustBeNumeric}
    reference
    options.Description (1, :) char = ''
end

% --- header of the reference, changed to float32 without scaling ---
if ~isstruct(reference)
    reference = niftiinfo(reference);
end
output              = reference;
output.Datatype     = 'single';
output.BitsPerPixel = 32;
output.MultiplicativeScaling = 1;
output.AdditiveOffset        = 0;
output.Description           = options.Description;

% --- output folder ---
folder = fileparts(file);
if ~isempty(folder) && ~exist(folder, 'dir')
    mkdir(folder);
end

% --- niftiwrite wants the name without extension; .gz decides the compression ---
compressed = endsWith(file, '.nii.gz');
base       = regexprep(file, '\.nii(\.gz)?$', '');
niftiwrite(single(imageData), base, output, 'Compressed', compressed);
end
