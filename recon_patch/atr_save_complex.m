function atr_save_complex(images, reference, outputFolder, tag, voxelSize)
%ATR_SAVE_COMPLEX Write the complex coil-combined INV1/INV2 images as real and imaginary NIfTI (ATR patch helper).
%   atr_save_complex(images, reference, outputFolder, tag, voxelSize) takes images, complex [x y z 2] =
%   sum_c I_c conj(w_c) with w_c the low-resolution INV2 of coil c (the same weights for INV1 and INV2), and
%   reference = sum_c |w_c|^2, and writes I = images / sqrt(reference) as float32 <tag>_inv-<1|2>_part-<real|imag>.nii.
%   The header is empty, as in retroMoCoBox's sn.m; atr.recon.reconstruct sets the voxel-to-world matrix afterwards.
%
%   See also atr.recon.reconstruct.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. GPL-3 (part of recon_patch), see recon_patch/LICENSE.

% --- output folder ---
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

% --- coil combination normalised by the weights ---
combined       = bsxfun(@rdivide, images, sqrt(reference));
inversionNames = {'inv-1', 'inv-2'};
origin         = size(combined(:, :, :, 1)) / 2 + 1;

% --- real and imaginary part of each inversion (NIfTI datatype 16: float32) ---
for iInversion = 1:2
    realImage = make_nii(single(real(combined(:, :, :, iInversion))), voxelSize, origin, 16);
    save_nii(realImage, fullfile(outputFolder, sprintf('%s_%s_part-real.nii', tag, inversionNames{iInversion})));
    imaginaryImage = make_nii(single(imag(combined(:, :, :, iInversion))), voxelSize, origin, 16);
    save_nii(imaginaryImage, fullfile(outputFolder, sprintf('%s_%s_part-imag.nii', tag, inversionNames{iInversion})));
end
end
