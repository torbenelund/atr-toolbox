# recon_patch: patched retroMoCoBox files (GPL-3)

These files are modified copies of files from retroMoCoBox 1.0.2dev by Daniel Gallichan
(<https://github.com/dgallichan/retroMoCoBox>), which is licensed under the GNU General Public License version 3.
The modified copies are therefore also under the GPL-3 (see `LICENSE` in this folder). The rest of atr-toolbox is
under the MIT licence; it calls these files only through `atr.recon.reconstruct`, which is optional.

| File | Origin | Change |
|---|---|---|
| `reconstructSiemensMPRAGEvolume.m` | `fatnavtools/` | keeps the complex coil-combined INV1/INV2 ('lowres' only, blocks marked `ATR PATCH`); optional Apple-GPU gridding; cached Tukey window (same result) |
| `performHostGRAPPArecon_RAMonly.m` | `fatnavtools/` | optional thread-based pool for the slice loop; choice of GRAPPA solver |
| `atr_save_complex.m` | new | writes the complex images (Re/Im NIfTI) |
| `atr_grappa_weights.m` | new | GRAPPA weights by `pinv` (original) or the normal equations |
| `atr_tukeyfilt3d.m` | new | `tukeyfilt3d` with the window kept between calls |
| `atr_nufft_adj_metal.m` | new | adjoint NUFFT with the gridding on the Apple GPU (`metal/nufft_adj_grid_metal`) |

Every change in the two original files is marked with a comment that starts with `ATR PATCH`. retroMoCoBox itself
must be installed separately; `atr.recon.reconstruct` puts this folder first on the path.
