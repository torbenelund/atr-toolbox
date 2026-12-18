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
  retroMoCoBox (`atr.recon.reconstruct`, GPL-3 part).

## Requirements

* MATLAB R2022a or later (tested with R2025a), with the Statistics and Machine Learning Toolbox and the Image
  Processing Toolbox.
* [SPM25](https://www.fil.ion.ucl.ac.uk/spm/), only for the B1+ coregistration and the segmentation.
* Optional: macOS on Apple Silicon for the Metal (Apple-GPU) code. The compiled MEX files are included; to rebuild
  them, run `metal/build_metal` (needs Xcode's command-line tools).
* Optional, for the reconstruction: retroMoCoBox 1.0.2dev, the MIRT table MEX files for your platform, the Parallel
  Computing Toolbox and about 64 GB RAM at 0.6 mm.

## Installation

```matlab
addpath('/path/to/atr-toolbox');
atr_setup();                          % without SPM
atr_setup('SPM', '/path/to/spm25');   % or with SPM
```

`atr_setup` adds the toolbox and its `metal/` folder to the path and checks the MATLAB release and toolboxes; run it
in every session, with or without SPM. Without SPM everything works except the functions that use it:
`atr.b1.to_target` (B1+ coregistration), `atr.tissue.segment` (segmentation), the steps of `atr.run_bids` that call
these two, and `spm_jsonread`/`spm_jsonwrite` in the sidecar example below; the first two stop with a message to
run `atr_setup('SPM', folder)`. `atr.recon.reconstruct` takes the SPM folder as an option of its own.

## Quick start

The toolbox reads NIfTI images and writes NIfTI maps; every example below goes from files to files.

A small demo data set (32 slices of a complex 0.9 mm MP2RAGE series) and a script that maps R1 with the four
look-ups are in [`demo/`](demo/README.md); it needs no SPM and runs in a few seconds.

### Scanner images: magnitude and UNI

The Siemens MP2RAGE product sequence reconstructs three image series, INV1, INV2 (magnitude) and UNI_Images.
Converted to NIfTI (e.g. with dcm2niix) they are all the toolbox needs. The UNI image must hold the raw scanner values
(0-4095), not a rescaled or denoised copy: it supplies the sign the magnitude images lack. dcm2niix's sidecars do not
hold all the timing the signal model needs, so the sequence parameters are given as a struct, read off the protocol.
For the 0.9 mm protocol A of the papers:

```matlab
nSlices        = 192;                  % slices per slab
partialFourier = 6/8;                  % partial Fourier along the slices (1 without)
sequence       = struct( ...
    'TR',    5, ...                    % MP2RAGE TR [s]
    'TI',    [1.08 2.47], ...          % TI1, TI2 [s]
    'FA',    [4 2], ...                % flip angles [deg]
    'ES',    0.00726, ...              % echo spacing [s]
    'nPart', nSlices * [partialFourier - 0.5, 0.5]);   % readouts before and after the k-space centre, here [48 96]
```

`atr.model.sequence(sequence)` checks the struct and shows what the toolbox will use. Then:

```matlab
atr.r1_map('sub-01_inv-1_part-mag_MP2RAGE.nii.gz', 'sub-01_inv-2_part-mag_MP2RAGE.nii.gz', sequence, 'out/sub-01', ...
    'ScannerUNI', 'sub-01_UNIT1.nii.gz', 'Method', {'UNI1D', 'ATR1D'});
```

This writes `out/sub-01_desc-head_mask.nii.gz`, `out/sub-01_desc-UNI1D_R1map.nii.gz` and
`out/sub-01_desc-ATR1D_R1map.nii.gz` (B1+ = 1, inversion efficiency 0.96), each R1 map with a JSON sidecar.

To keep the parameters with the images, add them to the sidecars of the two inversions (here those dcm2niix
wrote) with SPM's JSON functions; the sidecar can then take the place of `sequence`, and `atr.run_bids` reads the same:

```matlab
for k = 1:2
    file    = sprintf('sub-01_inv-%d_part-mag_MP2RAGE.json', k);
    sidecar = spm_jsonread(file);                        % what dcm2niix wrote
    sidecar.RepetitionTimePreparation = sequence.TR;
    sidecar.InversionTime             = sequence.TI(k);
    sidecar.FlipAngle                 = sequence.FA(k);
    sidecar.RepetitionTimeExcitation = sequence.ES;
    sidecar.AcquisitionMatrix        = [256 240 nSlices];   % read, phase, slices per slab
    sidecar.PartialFourier           = partialFourier;
    sidecar.PartialFourierDirection  = 'partition';
    spm_jsonwrite(file, sidecar, struct('prettyPrint', true));
end
atr.r1_map('sub-01_inv-1_part-mag_MP2RAGE.nii.gz', 'sub-01_inv-2_part-mag_MP2RAGE.nii.gz', ...
    'sub-01_inv-1_part-mag_MP2RAGE.json', 'out/sub-01', 'ScannerUNI', 'sub-01_UNIT1.nii.gz');
```

### Complex images

Real and imaginary images of the two inversions give all three contrasts, including the weighted 2D look-ups. The
sequence parameters are given as a struct, as above:

```matlab
atr.r1_map({'sub-01_inv-1_part-real_MP2RAGE.nii.gz', 'sub-01_inv-1_part-imag_MP2RAGE.nii.gz'}, ...
          {'sub-01_inv-2_part-real_MP2RAGE.nii.gz', 'sub-01_inv-2_part-imag_MP2RAGE.nii.gz'}, ...
          sequence, 'out/sub-01', 'Method', {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D'});
```

Images reconstructed from the raw (twix) data with `atr.recon.reconstruct` come with sidecars that hold all the
sequence parameters; there the inv-1 sidecar, e.g. `'sub-01_inv-1_MP2RAGE.json'`, can take the place of `sequence`.

### B1+ correction with a Sa2RAGE

A Sa2RAGE (scanner magnitude and UNI images, sequence parameters as above) gives a relative B1+ map, which SPM
coregisters to the MP2RAGE series. SPM reads no `.nii.gz`, so the coregistration inputs are written as `.nii`:

```matlab
% B1+ from the Sa2RAGE
nSlicesB1        = 48;                                 % the Sa2RAGE protocol of the papers
partialFourierB1 = 6/8;
sequenceB1       = struct('TR', 2.4, 'TI', [0.055 1.88], 'FA', [4 11], 'ES', 0.00218, ...
                          'nPart', nSlicesB1 * [partialFourierB1 - 0.5, 0.5]);
[S1, infoB1] = atr.io.read_image('sub-01_flip-1_inv-1_part-mag_TB1SRGE.nii.gz');
S2           = atr.io.read_image('sub-01_flip-2_inv-2_part-mag_TB1SRGE.nii.gz');
[B1, headB1] = atr.b1.sa2rage(S1, S2, sequenceB1, 'ScannerUNI', atr.io.read_image('sub-01_UNI_TB1SRGE.nii.gz'));
atr.io.write_image('out/sa2rage_B1.nii', single(B1), infoB1);
atr.io.write_image('out/sa2rage_head.nii', single(headB1), infoB1);
atr.io.write_image('out/sa2rage_inv2.nii', single(S2), infoB1);

% onto the grid of the MP2RAGE series (rigid, SPM), then R1 with B1+
[I2, info] = atr.io.read_image('sub-01_inv-2_part-mag_MP2RAGE.nii.gz');
atr.io.write_image('out/mp2rage_inv2.nii', single(I2), info);
B1Source    = struct('magnitude', 'out/sa2rage_inv2.nii', 'B1', 'out/sa2rage_B1.nii', 'head', 'out/sa2rage_head.nii');
[B1, valid] = atr.b1.to_target('out/mp2rage_inv2.nii', B1Source);
atr.io.write_image('out/sub-01_desc-B1inMP2RAGE_TB1map.nii.gz', single(B1 .* valid), info);
atr.r1_map('sub-01_inv-1_part-mag_MP2RAGE.nii.gz', 'sub-01_inv-2_part-mag_MP2RAGE.nii.gz', sequence, 'out/sub-01', ...
    'ScannerUNI', 'sub-01_UNIT1.nii.gz', 'B1', 'out/sub-01_desc-B1inMP2RAGE_TB1map.nii.gz');
```

This adds `out/sub-01_desc-ATR1DB1c_R1map.nii.gz` (B1+ corrected, inversion efficiency 0.96). Voxels without a valid
B1+ (0 in the map) use B1+ = 1.

### The eta(R1) line

`atr.eta.make_line()` returns the line calibrated in the companion paper: eta = 1.020 - 0.202 R1 between R1 = 0.05 and
2 s^-1, constant outside, pooled over three subjects. It holds for that set-up: 3 T, the adiabatic inversion pulse
and readout of the Siemens MP2RAGE product sequence. With another inversion pulse, field strength or amount of
magnetisation transfer in the readout, give your own line (below).

With `'Eta'`, R1 and eta are solved together in every voxel, with or without a B1+ map:

```matlab
atr.r1_map('sub-01_inv-1_part-mag_MP2RAGE.nii.gz', 'sub-01_inv-2_part-mag_MP2RAGE.nii.gz', sequence, 'out/sub-01', ...
    'ScannerUNI', 'sub-01_UNIT1.nii.gz', 'B1', 'out/sub-01_desc-B1inMP2RAGE_TB1map.nii.gz', ...
    'Eta', atr.eta.make_line());
```

This writes `out/sub-01_desc-ATR1DEtaR1_R1map.nii.gz` and the eta used per voxel, `..._desc-ATR1DEtaR1_eta.nii.gz`
(without `'B1'`: `desc-ATR1DEtaR1noB1`).

An own line is given by its values at two R1 values or by its coefficients:

```matlab
etaLine = atr.eta.make_line('Anchors', {[0.3 1.1], [0.96 0.80]});     % eta 0.96 at R1 = 0.3 s^-1, 0.80 at 1.1 s^-1
etaLine = atr.eta.make_line('Coefficients', [1.02 -0.20]);           % intercept, slope [s]
etaLine.eta([0.3 0.7 1.1])                                      % eta of CSF, GM, WM
```

To calibrate the line, scan one subject with two or more protocols that differ in their sensitivity to eta (TI,
flip angles or TR), each with its tissue maps and B1+ map in its own grid (as `atr.run_bids` writes them).
`atr.eta.calibrate` finds, for CSF, GM and WM, the constant eta at which the protocols give the same R1, and fits
the line through these three anchors:

```matlab
derivativePrefix = 'derivatives/atr-toolbox/sub-01/ses-1/anat/sub-01_ses-1_acq-';
rawPrefix        = 'sub-01/ses-1/anat/sub-01_ses-1_acq-';
protocolNames    = {'A900', 'B900', 'C900'};
for iProtocol = 1:numel(protocolNames)
    raw               = [rawPrefix protocolNames{iProtocol}];
    derivative        = [derivativePrefix protocolNames{iProtocol}];
    series(iProtocol) = struct( ...
        'inv1', {{[raw '_inv-1_part-real_MP2RAGE.nii.gz'], [raw '_inv-1_part-imag_MP2RAGE.nii.gz']}}, ...
        'inv2', {{[raw '_inv-2_part-real_MP2RAGE.nii.gz'], [raw '_inv-2_part-imag_MP2RAGE.nii.gz']}}, ...
        'seq',  [raw '_inv-1_MP2RAGE.json'], ...                   % or a struct, as above
        'GM',   [derivative '_label-GM_probseg.nii.gz'], ...
        'WM',   [derivative '_label-WM_probseg.nii.gz'], ...
        'CSF',  [derivative '_label-CSF_probseg.nii.gz'], ...
        'B1',   [derivative '_desc-B1inMP2RAGE_TB1map.nii.gz']);
end
[anchors, etaLine] = atr.eta.calibrate(series);     % anchors: R1 and eta per tissue, with leave-one-protocol-out ranges
atr.r1_map(..., 'Eta', etaLine);
```

With several subjects, pool their anchors and fit one line, as in the paper:

```matlab
pooled       = [anchors1; anchors2; anchors3];
coefficients = polyfit(pooled.R1, pooled.eta, 1);
etaLine         = atr.eta.make_line('Coefficients', [coefficients(2) coefficients(1)]);
```

### A whole BIDS data set

Complex MP2RAGE in `anat/` and Sa2RAGE as `fmap/*_flip-1_inv-1_TB1SRGE` and `*_flip-2_inv-2_TB1SRGE`, as in the
data set of the papers (per session the Sa2RAGE without an acq label, or else `acq-post`; option `'Sa2RAGEAcq'`).
`atr.run_bids` takes the sequence parameters from the sidecars, so they must hold the fields
`atr.recon.reconstruct` writes (`RepetitionTimePreparation`, `InversionTime`, `FlipAngle`,
`RepetitionTimeExcitation`, `AcquisitionMatrix`, `PartialFourier`):

```matlab
atr.run_bids('/data/my-bids-dataset');   % writes derivatives/atr-toolbox
```

`atr.run_bids` does all of the above per series, and also segments the R1 map (SPM) and NLM-filters the maps.
The building blocks (`atr.model.contrasts`, `atr.lookup`, `atr.tissue.head_mask`, ...) also work on arrays in
memory; see their help text.

## Modules

The toolbox is a package `+atr` with eight topic modules (classes of static methods) and three entry points.

| Module | Functions | Purpose |
|---|---|---|
| `atr.model` | `sequence`, `signal`, `contrasts`, `lookup_table` | the MP2RAGE signal model: sequence parameters from the BIDS sidecars (or a struct), closed-form signals (Sa2RAGE: saturation instead of inversion), UNI, DSR and ATR, look-up tables with their valid branches |
| `atr.lookup` | (a function) | R1 from the contrasts: UNI 1D, weighted 2D, ATR 1D; B1+; constant eta or eta(R1) |
| `atr.eta` | `make_line`, `calibrate` | the eta(R1) line: calibrated default or own anchors, and its calibration from two or more protocols |
| `atr.b1` | `sa2rage`, `to_target` | relative B1+ from a Sa2RAGE acquisition, and its rigid registration to an MP2RAGE series (SPM) |
| `atr.tissue` | `head_mask`, `segment` | head mask from the signal power; GM, WM and CSF maps from an R1 map (SPM) |
| `atr.nlm` | `denoise`, `match_kappa` | NLM filter of an R1 map (CPU or Apple GPU), and the strength that gives a chosen WM noise |
| `atr.io` | `read_image`, `write_image`, `find_series` | NIfTI with scaling; float32 output with the input geometry; the series of a BIDS data set |
| `atr.recon` | `reconstruct`, `read_header` | optional: complex reconstruction with retroMoCoBox (`recon_patch/`, GPL-3), and the geometry and sidecars from the header |
| `atr.r1_map`, `atr.run_bids` | | file-level entry points: one series, a whole BIDS data set |
| `atr.version` | | toolbox version, written to every derivative's JSON |

Every function has help text with the syntax, the options and an example, e.g. `help atr.lookup` or
`help atr.model.signal`; `help atr.model` lists the functions of a module. Version 2.0.0 moved the functions of
1.0.x into these modules (for example `atr.signal` is now `atr.model.signal`, `atr.eta_line` is
`atr.eta.make_line` and `atr.recon_mp2rage` is `atr.recon.reconstruct`); the results are unchanged.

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
  arXiv:[2612.24515](https://arxiv.org/abs/2612.24515) [physics.med-ph], 2026; doi:[10.48550/arXiv.2612.24515](https://doi.org/10.48550/arXiv.2612.24515).
* T. E. Lund, R. Sangill, M. S. Vinding. Lumping magnetisation transfer into the MP2RAGE inversion efficiency yields
  consistent R1 across protocols and resolutions.
  arXiv:[2612.24524](https://arxiv.org/abs/2612.24524) [physics.med-ph], 2026; doi:[10.48550/arXiv.2612.24524](https://doi.org/10.48550/arXiv.2612.24524).
* atr-toolbox, version 1.0.1. Zenodo, doi:[10.5281/zenodo.25242163](https://doi.org/10.5281/zenodo.25242163)
  (all versions: doi:[10.5281/zenodo.25207924](https://doi.org/10.5281/zenodo.25207924)).

## Acknowledgements

As described in the papers, the code was developed with the assistance of Claude Code (Anthropic; Claude Opus 5.5),
following the Frame–Explore–Refine–Commit (FERC) framework. The author defined the methods, reviewed and validated
all code against the published results, and takes full responsibility for it.

## Licence

MIT (see `LICENSE`), except the folder `recon_patch/`, which contains modified files of retroMoCoBox and is under the
GNU General Public License version 3 (see `recon_patch/LICENSE`).
