[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000578-blue)](https://doi.org/10.82901/nemar.nm000578)

# Analysis of non-linearities in local field potential oscillations: subthalamic nucleus recordings in Parkinson's disease OFF and ON medication

This raw BIDS iEEG dataset contains two examples of subthalamic local field potentials from one participant with Parkinson’s disease, recorded off and on levodopa.

## Source

Yeh CH (Chien-Hung Yeh), [Analysis of non-linearities in local field potential oscillations](https://data.mrc.ox.ac.uk/data-set/analysis_of_non-linearities), MRC BNDU, University of Oxford, 2020. The record lists CC-BY-SA-4.0 and requires login for downloads. The Oxford record and package README agree on the licence. This conversion is distributed under the same terms (see `LICENSE`).

The archive `PD_sharp_DoN_share.zip` contains 7,538,929 bytes. Its SHA-256 is `1c9e8955842747b0c35af19c8568441edb281f340acbf52821a118bf8efa14e0`. The archive checksum identifies the release because the record gives no dataset DOI.

## Scope and acquisition

Both example tables were converted. The remaining 16 package files, the tables themselves and the ZIP are absent from this revision. The examples cover one person from the wider study. There are two continuous runs and no session folders.

- `task-lfp_acq-medoff` is the OFF levodopa example from `OFFx.txt`, lasting 196.425 seconds.
- `task-lfp_acq-medon` is the ON levodopa example from `ONx.txt`, lasting 188.716 seconds.

The study recorded local field potentials while participants sat quietly. The six channels are adjacent bipolar contact pairs 01, 12 and 23 on right and left Medtronic 3389 leads. The study used a Texas Instruments INA 128 amplifier with a 1–250 Hz bandpass and a Cambridge Electronic Design 1401 digitizer at 1000 Hz. Both runs retain that rate. The source tables give no physical unit.

The converter wrote multiplexed float32 samples without additional filtering. The empty first value in the ON table is stored as NaN. The event tables mark that gap and the two medication intervals.

## Privacy and history

The two BrainVision headers specify six channels sampled at 1000 Hz. Each marker file contains a single New Segment marker without a date or time. Neither header nor marker file includes a participant name or a recording date. The OFF and ON signal files contain 196,425 and 188,716 six-channel samples, respectively. Reconstructing the multiplexed float32 data from the historical tables reproduced both files byte for byte.

The earlier screen could not inspect three MATLAB P-code files and one MEX binary inside the source ZIP. The ZIP and its 18 extracted files are present only in earlier commits. Those 19 paths account for 27 distinct Git blobs, including the archive pointer and earlier versions of the MATLAB scripts. A search of the four compiled files found no readable email addresses or user home paths. That search cannot exclude concealed content.

## Quality control

NeuralReport covers both recordings and their timelines. Its five timeline entries include internal markers. The BIDS event tables contain three annotations. The report does not establish signal quality.

## Ethics

The [study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7115847/) state the following.

> All experimental protocols were approved by the local ethics committee (at the Charité, University Medicine Berlin, Campus Virchow, Berlin, Germany) and all participants gave their written informed consent.

## Directory layout

The root participant table and JSON dictionary describe the labels used in the subject folders. Each `sub-*/ieeg/` directory groups the BrainVision signal (.eeg), header (.vhdr) and marker (.vmrk) files with their recording metadata, channel and event tables, and electrode information. Conversion scripts are in `code/`. The QC report and its summary are in `derivatives/neuralreport/`.
