"""kmrc1022 (convert-kaggle-mrc-20261022-r2; Bruno 2026-10-22 13:36 CEST 'push everything to nemar private ASAP'): MRC BNDU -> PRIVATE BIDS-iEEG.

  nfb  : d3-mrc-neurofeedback (He, Brown, Tan; doi:10.60964/bndu-4jde-7j28; CC BY-SA 4.0). FieldTrip structs strCali / strPinch /
         strTrial per hemisphere-session file P<k><L|R>[day]. Authors' processed signals (bipolar LFP, 0.5-100 Hz band-pass,
         49-50 Hz band-stop; EEG, EMG, accelerometer, force), 2048 Hz. Trials of one file are written in trial order into one
         epoched run (Trial: 80 x 8 s, Pinch: 80 x 6 s); Cali = one segment per calibration (discontinuous if several).
         float64 -> float32 BrainVision (read back == float32 cast of the release, checked per run); the release .mat files
         are kept unchanged in sourcedata/ (only the MAT text-header creation day set to 01) so nothing is lost. DERIVATIVE.
  s154 : s500-specialist-154 (Yeh et al. 2020; MRC BNDU 'analysis_of_non-linearities'; CC BY-SA 4.0): OFFx.txt / ONx.txt, raw
         bipolar STN LFP of one PD patient OFF and ON levodopa, 1 kHz, 6 channels, units not stated. Values written as float32
         (every text value equals its float32 value printed at the release precision, checked); release zip kept in sourcedata/.
Usage: python kmrc1022_conv_mrc.py nfb|s154 <out_tree>
"""
import glob, hashlib, io, json, os, re, shutil, sys, zipfile

import numpy as np
import scipy.io as sio

R = "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005"
sys.path.insert(0, f"{R}/harness")
from b3w3_common import wjson, wtsv, write_vhdr, scrub_mat_header, add_electrodes_na  # noqa: E402
import mne  # noqa: E402

mne.set_log_level("ERROR")
MODE, OUT = sys.argv[1], sys.argv[2]
COLS = ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "reference", "group", "status", "status_description", "description"]
PRIV = ("Private NEMAR copy of the MRC BNDU Data Sharing Platform (University of Oxford) record {rec}; do not publish. The record is "
        "released under CC BY-SA 4.0 behind the platform's login and download form; this copy was deposited as a PRIVATE, "
        "never-published NEMAR dataset by decision of Bruno Aristimunha (October 2026: \"push everything to nemar private\").")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ neurofeedback
EEG = {"Fz", "FCz", "Cz", "Oz", "C3", "C4", "CP3", "CP4", "Pz", "Fpz", "F3", "F4"}


def nfb_type(n):
    if n in EEG:
        return "EEG", "scalp EEG (release label)", "0.5", "100"
    if re.match(r"^[LR]\d\d?$", n):
        side = "left" if n[0] == "L" else "right"
        pair = n[1:]
        desc = f"{side} STN bipolar LFP, contacts {pair[0]}-{pair[1]}" if len(pair) == 2 else f"{side} STN LFP channel {pair} (release label)"
        return "DBS", desc + " (release: monopolar LFPs re-referenced to neighbouring-contact bipolar)", "0.5", "100"
    if n.lower().startswith("frc"):
        return "MISC", "pinch force (FrcL/FrcR = left/right hand; release Description.txt), low-pass 20 Hz", "n/a", "20"
    if re.match(r"^(Ha|Fa|EMG)", n, re.I):
        return "EMG", "EMG (release label; high-pass 0.5 Hz)", "0.5", "n/a"
    if re.match(r"^(Acc|ACC|Ac)", n):
        return "MISC", "accelerometer (release label; high-pass 0.5 Hz)", "0.5", "n/a"
    return "MISC", "release label; type not stated", "n/a", "n/a"


def nfb():
    X = f"{R}/work/d3-mrc-neurofeedback/extracted"
    sets = {"Cali": ("calibration", "strCali", glob.glob(f"{X}/LFP_NFB_eLife-Data-Cali/Cali/P*.mat")),
            "Pinch": ("pinch", "strPinch", glob.glob(f"{X}/LFP_NFB_eLife-Data-Pinch/Pinch/P*.mat")),
            "Trial": ("neurofeedback", "strTrial", glob.glob(f"{X}/LFP_NFB_eLife-Data-Trial_1/Trial_1/P*.mat") + glob.glob(f"{X}/LFP_NFB_eLife-Data-Trial_2/Trial_2/P*.mat"))}
    recs = []; subs = set()
    for folder, (task, var, files) in sets.items():
        for f in sorted(files):
            m = re.match(r"^P(\d+)([LR])(\d?)\.mat$", os.path.basename(f)); assert m, f
            k, hemi, day = int(m.group(1)), m.group(2), m.group(3)
            sub = f"sub-P{k:02d}"; subs.add(sub)
            ents = f"{sub}_task-{task}_acq-stn{'left' if hemi == 'L' else 'right'}" + (f"_run-{day}" if day else "")
            D = os.path.join(OUT, sub, "ieeg"); os.makedirs(D, exist_ok=True)
            s = sio.loadmat(f)[var][0, 0]
            labels = [str(np.asarray(c).ravel()[0]) for c in s["label"].ravel()]
            trials = [np.asarray(t, dtype=np.float64) for t in s["trial"].ravel()]
            fs = float(np.asarray(s["fsample"]).ravel()[0]) if "fsample" in s.dtype.names else 2048.0
            times = [np.asarray(t, dtype=np.float64).ravel() for t in s["time"].ravel()] if "time" in s.dtype.names else None
            nch = len(labels)
            assert all(t.shape[0] == nch for t in trials), f
            lens = [t.shape[1] for t in trials]
            stem = ents + "_ieeg"
            with open(os.path.join(D, stem + ".eeg"), "wb") as o:
                for t in trials:
                    np.ascontiguousarray(t.T.astype("<f4")).tofile(o)
            write_vhdr(os.path.join(D, stem), nch, fs, labels, ["n/a"] * nch,
                       comment=f"kmrc1022_conv_mrc.py: MRC BNDU neurofeedback {folder}/{os.path.basename(f)} {var}.trial concatenated in trial order, float32")
            back = np.fromfile(os.path.join(D, stem + ".eeg"), dtype="<f4").reshape(-1, nch)
            p = 0; rt = True; maxrel = 0.0
            for t in trials:
                b = back[p:p + t.shape[1]].T
                rt &= bool(np.array_equal(b, t.astype(np.float32), equal_nan=True))
                sc = float(np.nanmax(np.abs(t))) or 1.0
                maxrel = max(maxrel, float(np.nanmax(np.abs(b.astype(np.float64) - t))) / sc)
                p += t.shape[1]
            raw = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=False)
            mne_ok = bool(raw.n_times == sum(lens) and len(raw.ch_names) == nch)
            # events: one row per trial (+ time-zero marker for Trial/Pinch)
            ev = []; pos = 0
            for i, (t, n) in enumerate(zip(trials, lens)):
                t0 = float(times[i][0]) if times is not None else 0.0
                ev.append([round(pos / fs, 6), round(n / fs, 6), {"calibration": "calibration_segment", "pinch": "pinch_epoch", "neurofeedback": "neurofeedback_epoch"}[task],
                           i + 1, round(t0, 8) if times is not None else "n/a", pos])
                if times is not None:
                    z = int(np.argmin(np.abs(times[i])))
                    if abs(times[i][z]) < 0.5 / fs:
                        ev.append([round((pos + z) / fs, 6), 0.0, "go_cue" if task == "pinch" else "ball_movement_onset", i + 1, 0.0, pos + z])
                pos += n
            wtsv(os.path.join(D, ents + "_events.tsv"), ["onset", "duration", "trial_type", "trial", "release_time", "sample"], ev)
            rows = []
            for n in labels:
                ty, de, lo, hi = nfb_type(n)
                rows.append([n, ty, "n/a", lo, hi, fs, "bipolar" if ty == "DBS" else "n/a", n[0] if ty == "DBS" else "n/a", "good", "n/a", de])
            wtsv(os.path.join(D, ents + "_channels.tsv"), COLS, rows)
            cnt = {}
            for r_ in rows:
                cnt[r_[1]] = cnt.get(r_[1], 0) + 1
            side = {"RecordingType": "continuous"} if len(trials) == 1 else ({"RecordingType": "epoched", "EpochLength": round(lens[0] / fs, 6)} if len(set(lens)) == 1 else {"RecordingType": "discontinuous"})
            wjson(os.path.join(D, stem + ".json"), {
                "TaskName": task,
                "TaskDescription": {"calibration": "30 s rest calibration before neurofeedback training at the start of a session (release 'Cali')",
                                    "pinch": "cued pinch motor task epochs, time zero = go-cue (release 'Pinch'; 40 training + 40 no-training trials per file)",
                                    "neurofeedback": "neurofeedback phase epochs, time zero = onset of the basketball movement (release 'Trial'; 40 training + 40 no-training trials per file)"}[task],
                "Instructions": "Training trials: keep the basketball floating at the top of the screen (suppress STN beta bursts); no-training trials: watch the ball and get ready for the go-cue (release Description.txt)",
                "SamplingFrequency": fs, "PowerLineFrequency": 50,
                "SoftwareFilters": {"BandPass": {"Description": "EEG and LFP: zero-phase 8th-order Butterworth band-pass 0.5-100 Hz and band-stop 49-50 Hz; force low-pass 20 Hz; accelerometer and EMG high-pass 0.5 Hz (release Description.txt)"}},
                "iEEGReference": "bipolar between neighbouring DBS contacts (release Description.txt)", "iEEGGround": "n/a",
                "iEEGPlacementScheme": "bilateral subthalamic nucleus DBS leads, externalised (He et al. 2020)",
                "DBSChannelCount": cnt.get("DBS", 0), "EEGChannelCount": cnt.get("EEG", 0), "EMGChannelCount": cnt.get("EMG", 0), "MiscChannelCount": cnt.get("MISC", 0),
                "ECOGChannelCount": 0, "SEEGChannelCount": 0,
                "RecordingDuration": round(sum(lens) / fs, 6), **side})
            recs.append(dict(src=os.path.relpath(f, X), stem=stem, var=var, n_trials=len(trials), trial_lengths=sorted(set(lens)), nch=nch, labels=labels,
                             fs=fs, dur_s=sum(lens) / fs, roundtrip_f32=rt, max_rel_err_vs_f64=maxrel, mne_ok=mne_ok))
            print(stem, len(trials), sorted(set(lens)), "rt", rt, "maxrel %.2e" % maxrel, flush=True)
    # sourcedata: release mats (header day -> 01) + Description.txt
    SD = os.path.join(OUT, "sourcedata", "bndu-neurofeedback")
    src_ok = True
    for folder, (task, var, files) in sets.items():
        d = os.path.join(SD, folder); os.makedirs(d, exist_ok=True)
        for f in sorted(files):
            b = open(f, "rb").read(); nb, ch = scrub_mat_header(b)
            dst = os.path.join(d, os.path.basename(f))
            open(dst, "wb").write(nb)
            src_ok &= (len(nb) == len(b) and nb[116:] == b[116:])
    shutil.copy(f"{X}/LFP_NFB_eLife-Data-Cali/Cali/Description.txt", os.path.join(SD, "Description.txt"))
    subs = sorted(subs)
    add_electrodes_na(OUT, "No contact coordinates in the release; DBS channels are bipolar pairs of the STN leads (x, y, z = n/a).",
                      group_fn=lambda n: n[0], types=("DBS",), spatial_ref="none: the release has no electrode coordinates")
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "release_id", "diagnosis"], [[s, "P%d" % int(s[5:]), "Parkinson's disease"] for s in subs])
    wjson(os.path.join(OUT, "participants.json"), {"release_id": {"Description": "Patient number in the release file names (consistent with Table 1 of He et al. 2020)"},
                                                   "diagnosis": {"Description": "Parkinson's disease, externalised STN DBS leads (He et al. 2020)"}})
    for t in ("calibration", "pinch", "neurofeedback"):
        wjson(os.path.join(OUT, f"task-{t}_events.json"), {
            "trial_type": {"Description": "calibration_segment / pinch_epoch / neurofeedback_epoch = one release trial (cell of .trial); go_cue / ball_movement_onset = the sample where the release time vector is 0"},
            "trial": {"Description": "1-based index of the trial in the release struct (cell order kept)"},
            "release_time": {"Description": "release time-vector value (s) at the event sample: the first sample of the trial for epoch rows, 0 for time-zero rows", "Units": "s"},
            "sample": {"Description": "0-based sample in the concatenated run"}})
    hrs = sum(r["dur_s"] for r in recs) / 3600
    rec = "doi:10.60964/bndu-4jde-7j28 (https://data.mrc.ox.ac.uk/data-set/lfps-and-eegs-patients-parkinsons-disease-during-neurofeedback-training)"
    wjson(os.path.join(OUT, "dataset_description.json"), {
        "Name": "LFPs and EEGs from patients with Parkinson's disease during neurofeedback training (He, Brown, Tan; MRC BNDU) - private NEMAR copy, derivative",
        "BIDSVersion": "1.10.0", "DatasetType": "derivative", "License": "CC-BY-SA-4.0",
        "Authors": ["He, S.", "Brown, P.", "Tan, H."],
        "HowToAcknowledge": "Cite He S, Brown P, Tan H. LFPs and EEGs from patients with Parkinson's disease during neurofeedback training. University of Oxford, 2024. doi:10.60964/bndu-4jde-7j28; and He S et al. Subthalamic beta-targeted neurofeedback speeds up movement initiation but increases tremor in Parkinsonian patients. eLife 2020;9:e60979.",
        "ReferencesAndLinks": ["https://doi.org/10.60964/bndu-4jde-7j28", "https://doi.org/10.7554/eLife.60979"],
        "SourceDatasets": [{"DOI": "doi:10.60964/bndu-4jde-7j28", "URL": "https://data.mrc.ox.ac.uk/data-set/lfps-and-eegs-patients-parkinsons-disease-during-neurofeedback-training"}],
        "GeneratedBy": [{"Name": "Authors' processing", "Description": "Bipolar re-referencing; band-pass 0.5-100 Hz, band-stop 49-50 Hz (EEG/LFP); force low-pass 20 Hz; EMG/accelerometer high-pass 0.5 Hz; epoching into trials (release Description.txt)."},
                        {"Name": "kmrc1022_conv_mrc.py", "Description": "Trials concatenated per file into BrainVision float32 runs; original .mat files kept in sourcedata/. Code in code/."}]})
    ntask = {}
    for r_ in recs:
        t = r_["stem"].split("_")[1]; ntask[t] = ntask.get(t, 0) + 1
    open(os.path.join(OUT, "README"), "w").write(f"""# LFPs and EEGs from Parkinson's disease patients during STN beta neurofeedback (MRC BNDU) - PRIVATE NEMAR COPY, DERIVATIVE

{PRIV.format(rec=rec)}

## Source
- He S, Brown P, Tan H. "LFPs and EEGs from patients with Parkinson's disease during neurofeedback training". University of
  Oxford (MRC Brain Network Dynamics Unit), 2024. {rec}. Licence: CC BY-SA 4.0 (record page and download form).
- Publication: He S, Everest-Phillips C, Clouter A, Brown P, Tan H. Subthalamic beta-targeted neurofeedback speeds up movement
  initiation but increases tremor in Parkinsonian patients. eLife 2020;9:e60979. doi:10.7554/eLife.60979.

## What the release contains (and why this is a DERIVATIVE dataset)
12 patients with Parkinson's disease with externalised STN DBS leads (21 hemispheres, 8 of them recorded on two days).
The release has only the authors' processed, epoched signals: monopolar LFPs re-referenced to bipolar pairs of neighbouring
contacts, EEG and LFP band-pass filtered 0.5-100 Hz and band-stop filtered 49-50 Hz (zero-phase 8th-order Butterworth),
force low-pass 20 Hz, EMG and accelerometer high-pass 0.5 Hz, all at 2048 Hz (release Description.txt). There is no
continuous recording of a whole session.

## Layout
- `sub-P<kk>` = release patient P<k>; `acq-stnleft|stnright` = release file suffix L/R (hemisphere/contralateral hand trained);
  `run-1|2` = release day suffix 1/2 (absent when the hemisphere was recorded once). Runs per task: {', '.join(f'{k}: {v}' for k, v in sorted(ntask.items()))}.
- `task-neurofeedback` (release `Trial`, 80 trials x 8 s, time zero = basketball movement onset), `task-pinch` (release `Pinch`,
  80 trials x 6 s, time zero = go-cue), `task-calibration` (release `Cali`, the 30 s-plus rest calibration segment(s)).
  Trials of one file are concatenated in release order into one run (RecordingType epoched); `events.tsv` has one row per
  trial plus a row at the time-zero sample. The release does not say which trials are 'training' and which 'no training'
  (40 each per file).
- Channels as labelled in the release (EEG, bipolar STN LFP L01/L12/L23/R01/R12/R23, EMG, accelerometers, force FrcL/FrcR);
  the release states no units, so `units` is `n/a`. No electrode coordinates are released (electrodes.tsv x, y, z = n/a).
- Values: float32 (each value equals the float32 cast of the release float64 value, checked for every trial). The release
  `.mat` files are kept unchanged in `sourcedata/bndu-neurofeedback/` (only the MAT text-header creation day set to 01) for
  the full float64 precision. {hrs:.2f} h of epoched signal in total.
- Not included: the authors' analysis code and figure source data (`Code_LFP_NFB_eLife.zip`).
""")
    open(os.path.join(OUT, ".bidsignore"), "w").write("code/\n")
    return recs, subs, hrs, src_ok


# ------------------------------------------------------------------------------------------------ s154
def s154():
    Z = f"{R}/work/open500/s500-specialist-154/files/PD_sharp_DoN_share.zip"
    z = zipfile.ZipFile(Z)
    sub = "sub-01"; D = os.path.join(OUT, sub, "ieeg"); os.makedirs(D, exist_ok=True)
    recs = []
    for fn, cond in (("OFFx.txt", "off"), ("ONx.txt", "on")):
        lines = z.read("PD_sharp_DoN_share/" + fn).decode("latin1").splitlines()
        hdr = lines[0].split("\t"); labels = hdr[1:]
        toks = [l.split("\t") for l in lines[1:]]
        t = np.array([float(r[0]) for r in toks])
        x = np.array([[float(v) if v.strip() != "" else np.nan for v in r[1:]] for r in toks]).T
        fs = float(round(1.0 / float(np.median(np.diff(t))), 6))
        assert np.allclose(np.diff(t), 1 / fs, atol=1e-6) and t[0] == 0, fn
        nch, n = x.shape
        ents = f"{sub}_task-lfp_acq-med{cond}"
        stem = ents + "_ieeg"
        np.ascontiguousarray(x.T.astype("<f4")).tofile(os.path.join(D, stem + ".eeg"))
        write_vhdr(os.path.join(D, stem), nch, fs, labels, ["n/a"] * nch, comment=f"kmrc1022_conv_mrc.py: {fn} of PD_sharp_DoN_share.zip, float32 (units not stated)")
        back = np.fromfile(os.path.join(D, stem + ".eeg"), dtype="<f4").reshape(-1, nch).T
        # text-precision round trip: every non-empty token == float32 value printed with the token's decimals
        bad = 0; empty = 0
        for j, r in enumerate(toks):
            for c, v in enumerate(r[1:]):
                v = v.strip()
                if v == "":
                    empty += 1; bad += 0 if np.isnan(back[c, j]) else 1; continue
                dec = len(v.split(".")[1]) if "." in v else 0
                if float("%.*f" % (dec, back[c, j])) != float(v):
                    bad += 1
        raw = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=False)
        rt = bad == 0 and raw.n_times == n
        ev = [[0.0, round(n / fs, 6), f"levodopa_{cond}", 0]]
        if empty:
            ev.append([0.0, 0.0, "empty_cells_in_release_written_as_NaN", 0])
        wtsv(os.path.join(D, ents + "_events.tsv"), ["onset", "duration", "trial_type", "sample"], ev)
        wtsv(os.path.join(D, ents + "_channels.tsv"), COLS,
             [[c, "DBS", "n/a", "n/a", "n/a", fs, "bipolar", c[:4], "good", "n/a",
               f"{'right' if c[0] == 'r' else 'left'} STN bipolar LFP, contacts {c[-2]}-{c[-1]} (release column name)"] for c in labels])
        wjson(os.path.join(D, stem + ".json"), {
            "TaskName": "lfp", "TaskDescription": "Example raw STN LFP recording; the release does not describe the task (Yeh et al. 2020 analyse resting LFP)",
            "SamplingFrequency": fs, "PowerLineFrequency": 50, "SoftwareFilters": "n/a", "iEEGReference": "bipolar between neighbouring DBS contacts (column names rstn01..lstn23)",
            "iEEGGround": "n/a", "DBSChannelCount": nch, "ECOGChannelCount": 0, "SEEGChannelCount": 0,
            "RecordingType": "continuous", "RecordingDuration": round(n / fs, 6),
            "Medication": f"levodopa {cond.upper()} (release file name {fn})"})
        recs.append(dict(src=fn, stem=stem, nch=nch, n=n, fs=fs, dur_s=n / fs, empty_cells=empty, text_mismatch=bad, roundtrip=bool(rt)))
        print(stem, nch, n, fs, "empty", empty, "bad", bad, flush=True)
    add_electrodes_na(OUT, "No contact coordinates in the release (x, y, z = n/a).", group_fn=lambda n: n[:4], types=("DBS",),
                      spatial_ref="none: the release has no electrode coordinates")
    SD = os.path.join(OUT, "sourcedata", "bndu-analysis_of_non-linearities"); os.makedirs(SD, exist_ok=True)
    shutil.copy2(Z, os.path.join(SD, "PD_sharp_DoN_share.zip"))
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "diagnosis"], [[sub, "Parkinson's disease"]])
    wjson(os.path.join(OUT, "participants.json"), {"diagnosis": {"Description": "release README: a patient with Parkinson's disease"}})
    rec = "'Analysis of non-linearities' (https://data.mrc.ox.ac.uk/data-set/analysis_of_non-linearities)"
    wjson(os.path.join(OUT, "dataset_description.json"), {
        "Name": "Example raw STN LFP OFF and ON levodopa (Yeh et al. 2020, MRC BNDU 'Analysis of non-linearities') - private NEMAR copy",
        "BIDSVersion": "1.10.0", "DatasetType": "raw", "License": "CC-BY-SA-4.0", "Authors": ["Yeh, C.-H."],
        "HowToAcknowledge": "Cite Yeh C-H et al. 2020, Clin Neurophysiol 131:2086 and the MRC BNDU record 'Analysis of non-linearities' (University of Oxford, 2020).",
        "ReferencesAndLinks": ["https://data.mrc.ox.ac.uk/data-set/analysis_of_non-linearities"],
        "SourceDatasets": [{"URL": "https://data.mrc.ox.ac.uk/data-set/analysis_of_non-linearities", "Version": "PD_sharp_DoN_share.zip 7,538,929 B sha256 1c9e8955842747b0c35af19c8568441edb281f340acbf52821a118bf8efa14e0"}],
        "GeneratedBy": [{"Name": "kmrc1022_conv_mrc.py", "Description": "Text columns to BrainVision float32 (exact at the release's printed precision); release zip in sourcedata/."}]})
    hrs = sum(r["dur_s"] for r in recs) / 3600
    open(os.path.join(OUT, "README"), "w").write(f"""# Example raw STN LFP OFF and ON levodopa (Yeh et al. 2020; MRC BNDU) - PRIVATE NEMAR COPY

{PRIV.format(rec=rec)}

## Source
- MRC BNDU Data Sharing Platform, {rec}. Author: Chien-Hung Yeh; copyright University of Oxford 2020;
  licence CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/legalcode.txt), as stated in the release README.
- Publication: Yeh C-H et al. Clin Neurophysiol 2020;131:2086 (analysis of beta-band non-linearities, sharpness and DoNgap).
- The release is a MATLAB code package with two example data files: "OFFx.txt and ONx.txt: example real raw local field
  potentials (LFPs) from deep brain stimulation electrodes in the subthalamic nucleus in a patient with Parkinson's OFF and ON
  their levodopa medication" (release README).

## Contents
- One patient (`sub-01`), two continuous recordings (`acq-medoff`, `acq-medon`), 6 bipolar STN channels (rstn01, rstn12,
  rstn23, lstn01, lstn12, lstn23), 1000 Hz, {hrs * 3600:.1f} s in total ({hrs:.4f} h). Units are not stated in the release
  (`n/a`).
- Values written as float32; each value printed with the release's number of decimals equals the release text (checked for
  every cell). The first row of ONx.txt has an empty rstn01 cell, written as NaN (noted in events.tsv).
- `sourcedata/bndu-analysis_of_non-linearities/PD_sharp_DoN_share.zip`: the release, unchanged (code + text files).
""")
    open(os.path.join(OUT, ".bidsignore"), "w").write("code/\n")
    return recs, [sub], hrs, True


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    recs, subs, hrs, src_ok = nfb() if MODE == "nfb" else s154()
    os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
    for fn in (os.path.abspath(__file__), f"{R}/harness/b3w3_common.py"):
        shutil.copy(fn, os.path.join(OUT, "code", os.path.basename(fn)))
    json.dump(recs, open(os.path.join(OUT, "code", "conversion_report.json"), "w"), indent=0, default=str)
    key = "roundtrip_f32" if MODE == "nfb" else "roundtrip"
    ok = all(r[key] and r.get("mne_ok", True) for r in recs) and src_ok
    summ = dict(mode=MODE, runs=len(recs), subjects=subs, hours=hrs, rt_all=ok, sourcedata_identical_after_header=src_ok)
    json.dump(summ, open(os.path.join(OUT, "code", "summary.json"), "w"), indent=1)
    print(json.dumps(summ))
    print("CONVERT_DONE" if ok else "CONVERT_RT_FAIL")
