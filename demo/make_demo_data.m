function make_demo_data(dataset, options)
%MAKE_DEMO_DATA Cut the demo data out of the published data set (how demo/data was made; not needed to run the demo).
%   make_demo_data(dataset)
%   make_demo_data(dataset, 'Slices', nSlices)
%
%   Takes the 0.9 mm A900 series of sub-02, session 1, from OpenNeuro ds009211 (CC0), keeps 'Slices' axial slices
%   (third voxel axis, foot to head) centred on the slice with the most white matter, and writes them, with the
%   sidecars and the B1+ map in the same grid, to demo/data. Voxel values are copied unchanged; the voxel-to-world
%   matrix is shifted to the first kept slice.
%
%   Inputs
%     dataset   folder of the BIDS data set ds009211 version 1.0.1 (with derivatives/atr-toolbox)
%
%   Options
%     'Slices'  number of slices of the slab (default 32)
%
%   Example
%     make_demo_data('/data/ds009211');
%
%   See also run_demo.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    dataset (1, :) char {mustBeFolder}
    options.Slices (1, 1) double {mustBeInteger, mustBePositive} = 32
end
nSlices = options.Slices;

series      = 'sub-02_ses-1_acq-A900';
anatFolder  = fullfile(dataset, 'sub-02', 'ses-1', 'anat');
derivatives = fullfile(dataset, 'derivatives', 'atr-toolbox', 'sub-02', 'ses-1', 'anat');
dataFolder  = fullfile(fileparts(mfilename('fullpath')), 'data');

% --- the slab: centred on the slice with the most white matter (lateral ventricles and centrum semiovale) ---
whiteMatter      = atr.io.read_image(fullfile(derivatives, [series '_label-WM_probseg.nii.gz']));
whiteMatterArea  = squeeze(sum(sum(whiteMatter > 0.5, 1), 2));
[~, centreSlice] = max(whiteMatterArea);
firstSlice       = centreSlice - floor(nSlices / 2);
keptSlices       = firstSlice:firstSlice + nSlices - 1;

% --- the four complex images and the B1+ map, cut to the slab ---
inputFiles = { ...
    fullfile(anatFolder, [series '_inv-1_part-real_MP2RAGE.nii.gz']), ...
    fullfile(anatFolder, [series '_inv-1_part-imag_MP2RAGE.nii.gz']), ...
    fullfile(anatFolder, [series '_inv-2_part-real_MP2RAGE.nii.gz']), ...
    fullfile(anatFolder, [series '_inv-2_part-imag_MP2RAGE.nii.gz']), ...
    fullfile(derivatives, [series '_desc-B1inMP2RAGE_TB1map.nii.gz'])};
for iFile = 1:numel(inputFiles)
    [imageData, info] = atr.io.read_image(inputFiles{iFile});
    slab              = imageData(:, :, keptSlices);

    % voxel-to-world matrix of the slab: the world position of its first slice
    shift                = eye(4);
    shift(3, 4)          = firstSlice - 1;
    info.Transform.T     = (info.Transform.T' * shift)';
    info.ImageSize       = size(slab);
    [~, name, extension] = fileparts(inputFiles{iFile});
    atr.io.write_image(fullfile(dataFolder, [name extension]), slab, info);
end

% --- the sidecars, unchanged ---
for inversion = 1:2
    copyfile(fullfile(anatFolder, sprintf('%s_inv-%d_MP2RAGE.json', series, inversion)), dataFolder);
end
fprintf('demo data: slices %d to %d of %s in %s\n', keptSlices(1), keptSlices(end), series, dataFolder);
end
