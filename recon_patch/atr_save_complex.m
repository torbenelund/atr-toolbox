function atr_save_complex(images, reference, outputFolder, tag, voxelSize)
% ATR PATCH helper. ims: complex [x y z 2] = sum_c I_c .* conj(w_c), with
% w_c the low-res INV2 of coil c (same weights for INV1 and INV2);
% ref = sum_c |w_c|^2. Writes I = ims ./ sqrt(ref) as float32 Re/Im NIfTI
% (empty header like sn.m; affine is set afterwards from the raw header).

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. GPL-3 (part of recon_patch), see recon_patch/LICENSE.

if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end
I     = bsxfun(@rdivide, images, sqrt(reference));
names = {'inv-1','inv-2'};
for k = 1:2
    nifti = make_nii(single(real(I(:,:,:,k))), voxelSize, size(I(:,:,:,1))/2+1, 16);
    save_nii(nifti, fullfile(outputFolder, sprintf('%s_%s_part-real.nii', tag, names{k})));
    nifti = make_nii(single(imag(I(:,:,:,k))), voxelSize, size(I(:,:,:,1))/2+1, 16);
    save_nii(nifti, fullfile(outputFolder, sprintf('%s_%s_part-imag.nii', tag, names{k})));
end
end
