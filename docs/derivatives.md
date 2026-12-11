# Derivatives written by `atr.run_bids`

| Map | Name (`<stem>` = `sub-XX_ses-Y_acq-Z`) |
|---|---|
| head mask | `<stem>_desc-head_mask` |
| R1, B1+ = 1, eta 0.96 | `<stem>_desc-{UNI1D,UNIw2D,DSRw2D,ATR1D}_R1map` |
| ATR outside the valid segment | `<stem>_desc-ATROutOfRange_mask` |
| Sa2RAGE B1+ (session) | `sub-XX_ses-Y_desc-Sa2RAGE_TB1map`, `_desc-Sa2RAGEhead_mask`, `_desc-Sa2RAGEinv2_mag` |
| B1+ in the series grid | `<stem>_desc-B1inMP2RAGE_TB1map`, `_desc-B1valid_mask`, `_desc-B1coreg_xfm.json` |
| R1 with B1+ | `<stem>_desc-ATR1DB1c_R1map` |
| tissue maps | `<stem>_label-{GM,WM,CSF}_probseg` |
| eta(R1) | `<stem>_desc-ATR1DEtaR1[noB1]_{R1map,eta}` |
| NLM | `<stem>_desc-<map>NLM_R1map` |

All maps are `.nii.gz`; every R1 map has a JSON sidecar with the settings and the toolbox version.

`<map>` in the NLM names is any R1 map of the series (default UNI1D, UNIw2D, DSRw2D, ATR1D, ATR1DB1c, ATR1DEtaR1).
The folder `derivatives/atr-toolbox` also holds a `dataset_description.json` with the toolbox version.
