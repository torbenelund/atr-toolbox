function [B1, valid, coregistration] = b1_to_target(targetMagnitude, B1Magnitude, B1Map, B1Head, options)
%B1_TO_TARGET Resample a B1+ map onto the grid of an MP2RAGE series after rigid coregistration (SPM).
%   [B1, valid, coregistration] = atr.b1_to_target(targetMagnitude, B1Magnitude, B1Map, B1Head) registers the magnitude
%   image of the B1+ acquisition (B1Magnitude, e.g. the Sa2RAGE |INV2|) rigidly to the magnitude image of the series
%   (targetMagnitude, e.g. its |INV2|) with SPM's normalised mutual information, and samples the B1+ map (B1Map) and its
%   head mask (B1Head) trilinearly on the series' grid. All four inputs are NIfTI file names (.nii; SPM reads no .gz).
%   valid is true where the resampled head mask exceeds 0.99 and B1+ > 0; B1 is returned without masking.
%   coregistration holds the SPM rigid parameters and the cost function.
%
%   Options
%     'Sep'        sampling distances of spm_coreg [mm] (default [8 4 2])
%     'Tol'        tolerances of the six rigid parameters (default [0.01 0.01 0.01 0.001 0.001 0.001])
%     'Threshold'  minimum resampled head mask for a valid voxel (default 0.99)
%
%   Example
%     [B1, valid] = atr.b1_to_target('inv2.nii', 'sa2rage_inv2.nii', 'sa2rage_B1.nii', 'sa2rage_head.nii');
%
%   See also atr.sa2rage_b1, atr.lookup.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    targetMagnitude (1, :) char
    B1Magnitude (1, :) char
    B1Map (1, :) char
    B1Head (1, :) char
    options.Sep (1, :) double       = [8 4 2]
    options.Tol (1, 6) double       = [0.01 0.01 0.01 0.001 0.001 0.001]
    options.Threshold (1, 1) double = 0.99
end

% --- SPM must be on the path ---
if exist('spm_coreg', 'file') ~= 2
    error('atr:spm', 'SPM is needed: run atr_setup(''SPM'', folder) first.');
end

% --- rigid registration of the B1+ magnitude to the series' magnitude ---
targetVolume = spm_vol(targetMagnitude);
B1Volume     = spm_vol(B1Magnitude);
x            = spm_coreg(targetVolume, B1Volume, struct('cost_fun', 'nmi', 'sep', options.Sep, 'tol', options.Tol));

% --- voxel coordinates of every target voxel in the B1+ image ---
toB1        = B1Volume.mat \ spm_matrix(x(:)') * targetVolume.mat;
[i, j, k]   = ndgrid(1:targetVolume.dim(1), 1:targetVolume.dim(2), 1:targetVolume.dim(3));
coordinates = toB1 * [i(:) j(:) k(:) ones(numel(i), 1)]';
clear i j k

% --- trilinear sampling of B1+ and of its head mask ---
B1          = spm_sample_vol(spm_vol(B1Map), coordinates(1, :), coordinates(2, :), coordinates(3, :), 1);
headSampled = spm_sample_vol(spm_vol(B1Head), coordinates(1, :), coordinates(2, :), coordinates(3, :), 1);

% --- valid where the B1+ head mask covers the voxel almost fully ---
valid          = reshape(headSampled(:) > options.Threshold & B1(:) > 0, targetVolume.dim);
B1             = reshape(B1, targetVolume.dim);
coregistration = struct('coregParamsSpmMatrix', x(:)', 'cost', 'nmi', 'sep', options.Sep, 'tol', options.Tol);
end
