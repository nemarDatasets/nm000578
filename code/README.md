# Conversion code

## Shipped helpers

Conversion script: `code/convert_mrc_stnlfp.py`.

Third-party Python packages imported (not shipped): `mne`, `numpy`, `scipy`. Every other import resolves to the Python standard library or to a file in this `code/` folder.

The converter accepts the source root through the `DATA_ROOT` environment variable and writes to the output directory supplied on the command line. It consumes the unpacked MRC BNDU source files and does not require any machine-specific paths.
