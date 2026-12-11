function atr_save_complex(ims, ref, outDir, tag, voxdim)
% ATR PATCH helper. ims: complex [x y z 2] = sum_c I_c .* conj(w_c), with
% w_c the low-res INV2 of coil c (same weights for INV1 and INV2);
% ref = sum_c |w_c|^2. Writes I = ims ./ sqrt(ref) as float32 Re/Im NIfTI
% (empty header like sn.m; affine is set afterwards from the raw header).

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. GPL-3 (part of recon_patch), see recon_patch/LICENSE.

if ~exist(outDir,'dir'), mkdir(outDir); end
I     = bsxfun(@rdivide, ims, sqrt(ref));
names = {'inv-1','inv-2'};
for k = 1:2
    nii = make_nii(single(real(I(:,:,:,k))), voxdim, size(I(:,:,:,1))/2+1, 16);
    save_nii(nii, fullfile(outDir, sprintf('%s_%s_part-real.nii', tag, names{k})));
    nii = make_nii(single(imag(I(:,:,:,k))), voxdim, size(I(:,:,:,1))/2+1, 16);
    save_nii(nii, fullfile(outDir, sprintf('%s_%s_part-imag.nii', tag, names{k})));
end
end
