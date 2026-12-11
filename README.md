# atr-toolbox

R1 mapping with MP2RAGE in MATLAB: the arctan-ratio contrast (ATR), the classic UNI look-up and two weighted 2D
look-ups, B1+ correction with a Sa2RAGE map, and the tissue-dependent inversion efficiency eta(R1).

The toolbox works on any MP2RAGE data set: complex INV1/INV2 images, or the magnitude images and the UNI image that
the scanner writes. It is the code behind two papers (see [Citing](#citing)); the scripts that make their figures
and tables are in separate repositories and use a fixed release of this toolbox.

## What it does

* **ATR look-up.** ATR = atan2(2 Re(I1* I2), |I2|^2 - |I1|^2) / 2 pi is monotonic in R1 over the whole brain range,
  including the CSF range where UNI folds back, so R1 needs no nulling or masking.
* **UNI and DSR look-ups.** The classic MP2RAGE UNI look-up and two weighted (UNI, DSR) look-ups, for comparison.
* **B1+ correction.** A relative B1+ map from a Sa2RAGE acquisition (complex or UNI), rigidly registered to each
  MP2RAGE series with SPM; look-up tables on a B1+ grid, linear in B1+ between them.
* **eta(R1).** The inversion efficiency as a linear function of R1 (magnetisation transfer during the inversion
  lumped into eta), solved self-consistently per voxel.
* **Segmentation of the R1 map** (SPM25) and **noise-matched NLM filtering**, with an optional Apple-GPU (Metal)
  version.
* **BIDS in, BIDS derivatives out** with one call, `atr.run_bids`.
* **Optional reconstruction** of complex, FatNav motion-corrected images from Siemens raw data with a patched
  retroMoCoBox (`atr.recon_mp2rage`, GPL-3 part).

## Requirements

* MATLAB R2021a or later (tested with R2025a), with the Statistics and Machine Learning Toolbox and the Image
  Processing Toolbox.
* [SPM25](https://www.fil.ion.ucl.ac.uk/spm/), only for the B1+ coregistration and the segmentation.
* Optional: macOS on Apple Silicon for the Metal (Apple-GPU) code. The compiled MEX files are included; to rebuild
  them, run `metal/build_metal` (needs Xcode's command-line tools).
* Optional, for the reconstruction: retroMoCoBox 1.0.2dev, the MIRT table MEX files for your platform, the Parallel
  Computing Toolbox and about 64 GB RAM at 0.6 mm.

## Installation

```matlab
addpath('/path/to/atr-toolbox');
atr_setup('SPM', '/path/to/spm25');   % 'SPM' is optional
```

## Quick start

R1 of one series from complex images, with a constant inversion efficiency and B1+ = 1:

```matlab
I1 = atr.read_image({'sub-01_inv-1_part-real_MP2RAGE.nii.gz', 'sub-01_inv-1_part-imag_MP2RAGE.nii.gz'});
I2 = atr.read_image({'sub-01_inv-2_part-real_MP2RAGE.nii.gz', 'sub-01_inv-2_part-imag_MP2RAGE.nii.gz'});
seq = atr.sequence('sub-01_inv-1_MP2RAGE.json');      % TR, TI, flip angles, echo spacing, partitions
head = atr.head_mask(I1, I2);
[uni, dsr, a] = atr.contrasts(I1(head), I2(head));
R1 = atr.lookup(struct('uni', uni, 'dsr', dsr, 'atr', a), seq);   % ATR 1D, eta 0.96
```

From the scanner's magnitude and UNI images (no complex data). These are the three image series the Siemens
MP2RAGE product sequence reconstructs (INV1, INV2 and UNI_Images), converted to NIfTI, e.g. with dcm2niix. The UNI
image must be the raw scanner values (0-4095), not a rescaled or denoised copy; the magnitude images carry no sign,
which the UNI image supplies. dcm2niix's sidecars do not hold all the timing the model needs (the excitation spacing
and the partitions before the k-space centre), so the sequence parameters are given by hand from the protocol:

```matlab
mag1     = atr.read_image('sub-01_inv-1_part-mag_MP2RAGE.nii.gz');   % |INV1|
mag2     = atr.read_image('sub-01_inv-2_part-mag_MP2RAGE.nii.gz');   % |INV2|
uniImage = atr.read_image('sub-01_UNIT1.nii.gz');                    % scanner UNI, 0-4095
seq = atr.sequence(struct( ...
    'TR', 5, ...             % MP2RAGE TR [s]
    'TI', [0.7 2.5], ...     % TI1, TI2 [s]
    'FA', [4 5], ...         % flip angles [deg]
    'ES', 0.0071, ...        % echo spacing [s]
    'nPart', 192 * [0.75 - 0.5, 0.5]));   % readouts before and after the k-space centre: slices per slab and
                                          % partial Fourier along the slices (here 192 slices, 6/8)
head = atr.head_mask(mag1, mag2);
[~, ~, a] = atr.contrasts(mag1(head), mag2(head), 'ScannerUNI', uniImage(head));
R1 = zeros(size(mag1));                                              % back into the image grid
R1(head) = atr.lookup(struct('atr', a), seq);
```

With complex data the toolbox's own sidecars (`atr.recon_mp2rage`) hold all of these, and `atr.sequence` reads
them directly, as in the first example.

With a B1+ map in the grid of the series and the eta(R1) line:

```matlab
[R1, eta] = atr.lookup(c, seq, 'B1', B1(head), 'Eta', atr.eta_line());
```

The same from files, writing the maps:

```matlab
atr.r1map({inv1Real, inv1Imag}, {inv2Real, inv2Imag}, 'sub-01_inv-1_MP2RAGE.json', 'out/sub-01', ...
    'Method', {'UNI1D', 'ATR1D'}, 'B1', 'out/sub-01_desc-B1inMP2RAGE_TB1map.nii.gz', 'Eta', atr.eta_line());
```

A whole BIDS data set (complex MP2RAGE in `anat/`, Sa2RAGE as `fmap/*_TB1SRGE`):

```matlab
atr.run_bids('/data/my-bids-dataset');   % writes derivatives/atr-toolbox
```

## Functions

| Function | Purpose |
|---|---|
| `atr.sequence` | sequence parameters from the BIDS sidecars (or a struct) |
| `atr.signal` | closed-form MP2RAGE signals (Sa2RAGE: saturation instead of inversion) |
| `atr.contrasts` | UNI, DSR and ATR from complex images or from the scanner's UNI |
| `atr.lut` | look-up table with the valid branches |
| `atr.lookup` | R1 from the contrasts: UNI 1D, weighted 2D, ATR 1D; B1+; constant eta or eta(R1) |
| `atr.eta_line` | the eta(R1) line: calibrated default or own anchors |
| `atr.head_mask` | head mask from the signal power |
| `atr.sa2rage_b1` | relative B1+ from a Sa2RAGE acquisition |
| `atr.b1_to_target` | B1+ map registered and resampled to an MP2RAGE series (SPM) |
| `atr.segment_r1` | GM, WM and CSF maps from an R1 map (SPM) |
| `atr.nlm_filter`, `atr.nlm_match` | NLM filter of an R1 map, and the strength that gives a chosen WM noise |
| `atr.read_image`, `atr.write_image` | NIfTI with scaling; float32 output with the input geometry |
| `atr.bids`, `atr.r1map`, `atr.run_bids` | file-level entry points |
| `atr.recon_mp2rage` | optional: complex reconstruction with retroMoCoBox (`recon_patch/`, GPL-3) |
| `atr.version` | toolbox version, written to every derivative's JSON |

Every function has help text with the syntax, the options and an example: `help atr.lookup`.

## Derivatives

`atr.run_bids` writes, per series, `desc-<method>_R1map` (B1+ = 1, eta 0.96), `desc-ATR1DB1c_R1map` (measured B1+),
`desc-ATR1DEtaR1_R1map` and `_eta` (B1+ and eta(R1)), `desc-ATR1DEtaR1noB1_R1map`, `label-{GM,WM,CSF}_probseg`,
the B1+ map in the series' grid and the head mask; optionally `desc-<map>NLM_R1map`. Every R1 map has a JSON sidecar
with the settings and the toolbox version. The full list is in [`docs/derivatives.md`](docs/derivatives.md).

## Validation

Every function that replaces code used for the papers reproduces the published maps of the papers' data set bit for
bit (R1 look-ups, eta(R1) and eta maps, Sa2RAGE B1+, coregistration, segmentation, NLM on the CPU). The Metal NLM
differs from the CPU filter by single-precision rounding only (at most 4e-6 s^-1).

## Citing

If you use the toolbox, please cite the paper(s) whose method you use, and the archived release of the toolbox:

* T. E. Lund, R. Sangill, M. S. Vinding. The arctan-ratio contrast: MP2RAGE R1 mapping without R1-nulling.
  arXiv (to be added).
* T. E. Lund, R. Sangill, M. S. Vinding. Lumping magnetisation transfer into the MP2RAGE inversion efficiency yields
  consistent R1 across protocols and resolutions.
  arXiv (to be added).
* atr-toolbox, version (to be added), Zenodo, DOI (to be added).

## Licence

MIT (see `LICENSE`), except the folder `recon_patch/`, which contains modified files of retroMoCoBox and is under the
GNU General Public License version 3 (see `recon_patch/LICENSE`).
