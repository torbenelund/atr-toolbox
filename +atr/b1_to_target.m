function [B1, valid, coreg] = b1_to_target(targetMag, b1Mag, b1Map, b1Head, opts)
%B1_TO_TARGET Resample a B1+ map onto the grid of an MP2RAGE series after rigid coregistration (SPM).
%   [B1, valid, coreg] = atr.b1_to_target(targetMag, b1Mag, b1Map, b1Head) registers the magnitude image of the
%   B1+ acquisition (b1Mag, e.g. the Sa2RAGE |INV2|) rigidly to the magnitude image of the series (targetMag, e.g.
%   its |INV2|) with SPM's normalised mutual information, and samples the B1+ map (b1Map) and its head mask
%   (b1Head) trilinearly on the series' grid. All four inputs are NIfTI file names (.nii; SPM reads no .gz).
%   valid is true where the resampled head mask exceeds 0.99 and B1+ > 0; B1 is returned without masking.
%   coreg holds the SPM rigid parameters and the cost function.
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
    targetMag (1, :) char
    b1Mag (1, :) char
    b1Map (1, :) char
    b1Head (1, :) char
    opts.Sep (1, :) double       = [8 4 2]
    opts.Tol (1, 6) double       = [0.01 0.01 0.01 0.001 0.001 0.001]
    opts.Threshold (1, 1) double = 0.99
end

% --- SPM must be on the path ---
if exist('spm_coreg', 'file') ~= 2
    error('atr:spm', 'SPM is needed: run atr_setup(''SPM'', folder) first.');
end

% --- rigid registration of the B1+ magnitude to the series' magnitude ---
VG = spm_vol(targetMag);
VF = spm_vol(b1Mag);
x  = spm_coreg(VG, VF, struct('cost_fun', 'nmi', 'sep', opts.Sep, 'tol', opts.Tol));

% --- voxel coordinates of every target voxel in the B1+ image ---
toB1      = VF.mat \ spm_matrix(x(:)') * VG.mat;
[i, j, k] = ndgrid(1:VG.dim(1), 1:VG.dim(2), 1:VG.dim(3));
c         = toB1 * [i(:) j(:) k(:) ones(numel(i), 1)]';
clear i j k

% --- trilinear sampling of B1+ and of its head mask ---
B1          = spm_sample_vol(spm_vol(b1Map), c(1, :), c(2, :), c(3, :), 1);
headSampled = spm_sample_vol(spm_vol(b1Head), c(1, :), c(2, :), c(3, :), 1);

% --- valid where the B1+ head mask covers the voxel almost fully ---
valid = reshape(headSampled(:) > opts.Threshold & B1(:) > 0, VG.dim);
B1    = reshape(B1, VG.dim);
coreg = struct('coregParamsSpmMatrix', x(:)', 'cost', 'nmi', 'sep', opts.Sep, 'tol', opts.Tol);
end
