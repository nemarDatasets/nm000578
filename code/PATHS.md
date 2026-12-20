# Reproducible conversion paths

The conversion code contains no machine-specific absolute paths. Set `DATA_ROOT` to the directory containing the source inputs, and pass the destination BIDS tree as the final CLI argument.

```sh
DATA_ROOT=<PATH_TO_DATA> python code/convert_mrc_stnlfp.py s154 <PATH_TO_DATA>/bids-output
```

For the `s154` mode, `DATA_ROOT/source/PD_sharp_DoN_share.zip` is the original archive input when reproducing the historical conversion. This release retains the already unpacked equivalent under `sourcedata/bndu-analysis_of_non-linearities/PD_sharp_DoN_share/`.
