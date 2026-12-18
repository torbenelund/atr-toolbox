# Changelog

## 2.0.0

The functions of 1.0.x are grouped into eight topic modules (classes of static methods); the R1, B1+, eta, tissue and
NLM maps of the papers' data set are unchanged, bit for bit.

### New names

| 1.0.x | 2.0.0 |
|---|---|
| `atr.sequence`, `atr.signal`, `atr.contrasts`, `atr.lookup_table` | `atr.model.sequence`, `atr.model.signal`, `atr.model.contrasts`, `atr.model.lookup_table` |
| `atr.eta_line`, `atr.calibrate_eta` | `atr.eta.make_line`, `atr.eta.calibrate` |
| `atr.sa2rage_b1`, `atr.b1_to_target` | `atr.b1.sa2rage`, `atr.b1.to_target` |
| `atr.head_mask`, `atr.segment_r1` | `atr.tissue.head_mask`, `atr.tissue.segment` |
| `atr.nlm_filter`, `atr.nlm_match` | `atr.nlm.denoise`, `atr.nlm.match_kappa` |
| `atr.read_image`, `atr.write_image`, `atr.bids` | `atr.io.read_image`, `atr.io.write_image`, `atr.io.find_series` |
| `atr.recon_mp2rage`, `atr.recon_mp2rage(..., 'HeaderOnly', true)` | `atr.recon.reconstruct`, `atr.recon.read_header` |

`atr.lookup`, `atr.r1_map`, `atr.run_bids` and `atr.version` keep their names.

### Changed calls

* `atr.b1.to_target(targetMagnitude, B1Source)`: the three file names of the B1+ acquisition are one struct
  (`.magnitude`, `.B1`, `.head`) instead of three positional inputs of the same kind.
* `run_demo('OutFolder', folder)` and `make_demo_data(dataset, 'Slices', n)`: optional inputs are Name-Value options.
* Every public function validates its inputs in an `arguments` block (also `atr.model.apply_atr`, `atr.nlm.robust_sd`).

### New

* `atr.nlm.first_difference_noise`: the noise estimate of the NLM noise map, now public.
* `atr.model.apply_atr`: the ATR1D look-up with a given table (used by `atr.lookup`; the eta paper's code calls it
  instead of keeping a copy).
* `demo/`: 32 slices of a complex 0.9 mm MP2RAGE series with its B1+ map (from ds009211, CC0) and `run_demo`, which
  maps R1 with UNI1D, UNIw2D, DSRw2D and ATR1D.

### Fixes

* `atr.recon`: the axis permutation of the voxel-to-world matrix follows the patched reconstruction for in-plane
  rotations of -45 degrees or less and above 135 degrees, and the main slab orientation is found as Siemens does
  (largest absolute component of the normal). Unchanged for the papers' data. The sidecars take the nominal field
  strength and the scanner model from the header; required folders are checked first; a temporary working folder
  is deleted afterwards.
* `atr.recon` writes the BIDS-recommended keys the validator asked for (InstitutionName, SoftwareVersions,
  SequenceName, PulseSequenceDetails, ScanningSequence, SequenceVariant, ScanOptions, ReceiveCoilName,
  ReceiveCoilActiveElements, ParallelAcquisitionTechnique, CoilCombinationMethod, NonlinearGradientCorrection) and
  ParallelReductionFactorOutOfPlane, and sets the NIfTI units (mm, s). The address, serial number and station name
  of the scanner are not written.
* `atr.b1.sa2rage(..., 'Curve', 'ratio')` matches Re(I1)/Re(I2) of the data (1.0.x compared it with UNI).
* `atr.tissue.segment` reads the R1 map with its scaling and writes the clipped copy as float32.
* `atr.eta.calibrate`: leave-one-protocol-out ranges are NaN with two protocols; too few voxels of a tissue is an
  error ('MinVoxels').
* `atr.run_bids` checks the NLM options before the long steps.
* `atr.nlm.denoise`: non-finite voxels inside the head keep their value, as the help text says.
* Input checks in `atr.eta.make_line`, `atr.lookup`, `atr.model.sequence`, `atr.io.write_image` (description of
  at most 80 characters) and `atr.io.find_series` (series with run or rec entities, sidecars per part, missing
  files).
* `'B1Valid'` of `atr.r1_map` is valid where > 0.5, as in `atr.eta.calibrate`.
* The R1 sidecars list the scanner-UNI and B1+ map files among their Sources.
* MATLAB R2022a or later (`writelines`); 1.0.x said R2021a.

## 1.0.1

BIDS names of the Sa2RAGE (flip-1_inv-1, flip-2_inv-2; acq-post).

## 1.0.0

First release.
