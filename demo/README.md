# Demo

A small complex MP2RAGE data set and a script that makes R1 maps from it with the four look-ups of the toolbox.

```matlab
addpath('/path/to/atr-toolbox');
atr_setup();
addpath(fullfile(fileparts(which('atr_setup')), 'demo'));
files = run_demo;                     % R1 maps in tempdir/atr_demo, figure of the middle slice
```

The demo needs no SPM and runs in a few seconds. It writes R1 maps with UNI1D, UNIw2D, DSRw2D and ATR1D (constant
inversion efficiency 0.96, B1+ = 1) and with ATR1D and the B1+ map, and shows the middle slice of each:

![R1 maps of the demo data](demo.png)

In the ventricles UNI1D gives a grey value: UNI folds back in the CSF range, so its monotonic branch ends there.
The 2D look-ups and ATR1D follow R1 down into that range.

## Data

`data/` holds 32 axial slices (0.9 mm isotropic) of the A900 protocol of sub-02, session 1, of the data set
[OpenNeuro ds009211 version 1.0.1](https://doi.org/10.18112/openneuro.ds009211.v1.0.1) (3 T, CC0):

| File | Content |
|---|---|
| `sub-02_ses-1_acq-A900_inv-<1\|2>_part-<real\|imag>_MP2RAGE.nii.gz` | complex INV1 and INV2, coil-combined |
| `sub-02_ses-1_acq-A900_inv-<1\|2>_MP2RAGE.json` | BIDS sidecars with the sequence parameters |
| `sub-02_ses-1_acq-A900_desc-B1inMP2RAGE_TB1map.nii.gz` | relative B1+ (Sa2RAGE) in the grid of the series |

The voxel values are those of the data set, unchanged; `make_demo_data` shows how the slices were cut out. The data
are released under CC0, like the data set.
