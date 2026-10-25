#!/usr/bin/env python3
"""zenodo:23327706 Gedankien...Lega 2026 scopolamine: bipolar hippocampal LFP epochs -> private BIDS-iEEG draft.
Run INSIDE a Voyager Job (NO upload, NO NEMAR). Restricted numpy-only unpickler (never plain pickle.load).
Source files: work/unlock400/lega/files/{placebo,scopolamine}_block_{1..4}_UT<code>.pkl, each a numpy ndarray
(n_epochs, n_channels, n_samples=4500) float64, 1 kHz, bipolar hippocampal contacts; one file missing
(placebo_block_2_UT381) per the publisher's own file list (checked: 87 of 88 combinations present).
Writes $RUN/lega_23327706/bids_draft/ (rebuilt each run).
"""
import collections, csv, glob, hashlib, json, os, re, shutil, sys
import numpy as np
import pickle

R = "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261001"
RUN = os.environ["RUN"]
SRC = os.path.join(R, "work/unlock400/lega/files")
D = os.path.join(RUN, "lega_23327706")
OUT = os.path.join(D, "bids_draft")
SFREQ = 1000.0
EPLEN = 4500  # samples = 4.5 s
REC = []

ALLOWED_MODULES = ("numpy", "numpy.core.multiarray", "builtins", "collections")


class RestrictedUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if not any(module == m or module.startswith(m + ".") for m in ALLOWED_MODULES):
            raise pickle.UnpicklingError(f"REFUSED global: {module}.{name}")
        return super().find_class(module, name)


def safe_load(path):
    with open(path, "rb") as f:
        return RestrictedUnpickler(f).load()


def wtsv(p, cols, rows):
    with open(p, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow(["n/a" if (v is None or v == "") else v for v in r])


def _jd(o):
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def wjson(p, o):
    with open(p, "w") as f:
        json.dump(o, f, indent=2, ensure_ascii=False, default=_jd)
        f.write("\n")


def write_brainvision(d, base, data_uv, sfreq, ch_names, n_ep, ep_len):
    """data_uv: (n_ch, n_samp) microvolts, multiplexed IEEE float32. pybv expects VOLTS, so scale by 1e-6
    (restart-2 fix: the first run passed µV values and the file held values x1e6)."""
    import pybv
    pybv.write_brainvision(data=data_uv * 1e-6, sfreq=sfreq, ch_names=ch_names, fname_base=base, folder_out=d,
                            overwrite=True, unit="µV", fmt="binary_float32")
    # add New Segment markers at every epoch start (append to the vmrk pybv wrote)
    vmrk = os.path.join(d, base + ".vmrk")
    lines = open(vmrk, encoding="utf-8").read().splitlines()
    mk_idx = 1
    for ln in lines:
        if ln.startswith("Mk"):
            mk_idx += 1
    extra = [f"Mk{mk_idx + i}=New Segment,,{i * ep_len + 1},1,0" for i in range(n_ep)]
    with open(vmrk, "a", encoding="utf-8") as f:
        f.write("\n".join(extra) + "\n")


def main():
    if os.path.exists(os.path.join(OUT, ".nemar")):
        sys.exit("REFUSE: tree has .nemar")
    if os.path.isdir(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT, mode=0o700)

    files = sorted(glob.glob(os.path.join(SRC, "*_block_*_UT*.pkl")))
    pat = re.compile(r"(placebo|scopolamine)_block_(\d)_UT(\d+)\.pkl$")
    by_sub_cond = collections.defaultdict(dict)  # (sub, cond) -> {block: (n_ep, n_ch, arr)}
    chan_count = {}
    total_epochs = 0
    sessions_table = collections.defaultdict(list)
    missing_expected = []
    subs = sorted({pat.search(f).group(3) for f in files})
    conds = ["placebo", "scopolamine"]
    dup_groups = {}  # (sub, cond) -> {md5: [block numbers]}
    for sub in subs:
        for cond in conds:
            groups = collections.OrderedDict()
            for block in (1, 2, 3, 4):
                fn = f"{cond}_block_{block}_UT{sub}.pkl"
                fp = os.path.join(SRC, fn)
                if not os.path.exists(fp):
                    missing_expected.append(fn)
                    continue
                h = hashlib.md5()
                with open(fp, "rb") as fh:
                    for chunk in iter(lambda: fh.read(1 << 22), b""):
                        h.update(chunk)
                groups.setdefault(h.hexdigest(), []).append(block)
            dup_groups[(sub, cond)] = groups
            for k, (md5, blocks) in enumerate(groups.items(), start=1):
                arr = safe_load(os.path.join(SRC, f"{cond}_block_{blocks[0]}_UT{sub}.pkl"))
                assert isinstance(arr, np.ndarray) and arr.ndim == 3 and arr.shape[2] == EPLEN, (sub, cond, getattr(arr, "shape", None))
                n_ep, n_ch, n_samp = arr.shape
                chan_count.setdefault(sub, n_ch)
                assert chan_count[sub] == n_ch, (sub, "channel count varies", chan_count[sub], n_ch)
                by_sub_cond[(sub, cond)][k] = (arr, md5, blocks)
                total_epochs += n_ep

    for sub in subs:
        n_ch = chan_count[sub]
        ch_names = [f"hip{str(i + 1).zfill(2)}" for i in range(n_ch)]
        for cond in conds:
            blocks = by_sub_cond.get((sub, cond), {})
            if not blocks:
                continue
            multi = len(blocks) > 1
            for block, (arr, md5, src_blocks) in sorted(blocks.items()):
                n_ep, n_ch2, n_samp = arr.shape
                x = arr.transpose(1, 0, 2).reshape(n_ch2, n_ep * n_samp)  # (ch, ep*samp) concatenated in source epoch order
                ent = f"sub-UT{sub}_ses-{cond}_task-assocrecog" + (f"_run-{block}" if multi else "")
                d = os.path.join(OUT, f"sub-UT{sub}", f"ses-{cond}", "ieeg")
                os.makedirs(d, exist_ok=True)
                base = ent + "_ieeg"
                write_brainvision(d, base, x, SFREQ, ch_names, n_ep, EPLEN)
                # round-trip check
                import mne
                got = mne.io.read_raw_brainvision(os.path.join(d, base + ".vhdr"), preload=True, verbose="error").get_data() * 1e6
                err = float(np.max(np.abs(got - x)) / max(float(np.max(np.abs(x))), 1e-12))
                del got
                rows = [{"name": n, "type": "SEEG", "units": "µV", "low_cutoff": "n/a", "high_cutoff": "n/a",
                         "sampling_frequency": SFREQ, "reference": "bipolar (adjacent hippocampal contact pair)",
                         "group": "hippocampus", "status": "good", "status_description": "n/a",
                         "description": "bipolar-referenced hippocampal contact pair, channel index assigned by this conversion (source releases no contact labels)"}
                        for n in ch_names]
                cols = list(rows[0].keys())
                wtsv(os.path.join(d, ent + "_channels.tsv"), cols, [[r[c] for c in cols] for r in rows])
                ev = [[round(i * EPLEN / SFREQ, 6), round(EPLEN / SFREQ, 6), "epoch_start", i * EPLEN, i + 1] for i in range(n_ep)]
                wtsv(os.path.join(d, ent + "_events.tsv"), ["onset", "duration", "trial_type", "sample", "epoch_index"], ev)
                dur = x.shape[1] / SFREQ
                wjson(os.path.join(d, ent + "_ieeg.json"), {
                    "TaskName": "assocrecog",
                    "TaskDescription": f"Associative recognition memory task, {cond} session: bipolar hippocampal LFP, {n_ep} discontinuous {EPLEN / SFREQ:.1f}-s epochs concatenated in source order (each epoch_start event marks a boundary).",
                    "SamplingFrequency": SFREQ, "PowerLineFrequency": "n/a",
                    "RecordingType": "epoched", "EpochLength": EPLEN / SFREQ, "RecordingDuration": dur,
                    "SEEGChannelCount": n_ch, "ECOGChannelCount": 0, "EEGChannelCount": 0, "EOGChannelCount": 0,
                    "ECGChannelCount": 0, "EMGChannelCount": 0, "MiscChannelCount": 0, "TriggerChannelCount": 0,
                    "iEEGReference": "bipolar (adjacent hippocampal contact pairs)", "iEEGGround": "n/a",
                    "iEEGPlacementScheme": "stereo-EEG hippocampal depth electrodes, bipolar-referenced contact pairs",
                    "ElectricalStimulation": False, "SoftwareFilters": "n/a",
                    "SubjectArtefactDescription": f"{n_ep} discontinuous preprocessed epochs of {EPLEN} samples concatenated in source order; NOT a continuous recording. Units are µV (as provided by the authors' release)."})
                eb = f"sub-UT{sub}_ses-{cond}_space-Other"
                wtsv(os.path.join(d, eb + "_electrodes.tsv"), ["name", "x", "y", "z", "size", "group"],
                     [[n, "n/a", "n/a", "n/a", "n/a", "hippocampus"] for n in ch_names])
                wjson(os.path.join(d, eb + "_coordsystem.json"),
                      {"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "n/a",
                       "iEEGCoordinateSystemDescription": "No contact coordinates are part of the source release; bipolar hippocampal channel labels hipNN are assigned by this conversion."})
                rec = dict(sub=f"UT{sub}", cond=cond, block=block, source_md5=md5,
                           source_files=[f"{cond}_block_{b}_UT{sub}.pkl" for b in src_blocks], n_epochs=n_ep, n_channels=n_ch, n_samples=x.shape[1],
                           duration_s=dur, roundtrip_max_rel_err=err, roundtrip_ok=err < 1e-6,
                           spot_check=[{"epoch_index": i + 1, "first3_source": arr[i, 0, :3].tolist()} for i in (0, n_ep // 2, n_ep - 1)])
                REC.append(rec)
                sessions_table[f"UT{sub}"].append([cond, block, n_ch, n_ep])
                del x
                print("RUN", json.dumps({k: v for k, v in rec.items() if k != "spot_check"}, default=_jd), flush=True)

    wjson(os.path.join(OUT, "events.json"), {
        "onset": {"Description": "start of the epoch in the concatenated run file", "Units": "s"},
        "duration": {"Description": "epoch length (4500 samples at 1000 Hz = 4.5 s)", "Units": "s"},
        "trial_type": {"Description": "epoch_start = start of a discontinuous 4.5-s epoch (no further trial labelling is in the public release files used)"},
        "sample": {"Description": "0-based sample index of onset in the concatenated file"},
        "epoch_index": {"Description": "1-based position of the epoch in this run, in source array order"}})
    dup_report = {f"UT{k[0]}/{k[1]}": {m: v for m, v in g.items()} for k, g in dup_groups.items()}
    n_dup_files = sum(len(b) - 1 for g in dup_groups.values() for b in g.values())
    parts = [[f"sub-UT{s}", "homo sapiens", "n/a"] for s in subs]
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "species", "sex"], parts)
    wjson(os.path.join(OUT, "participants.json"), {"participant_id": {"Description": "de-identified patient study code used by the authors (UT### Zenodo file naming)"},
                                                    "species": {"Description": "species"}, "sex": {"Description": "not released in these files"}})

    refs = ["Gedankien T, Kriegel J, Zabeh E, McDonagh D, Lega B, Jacobs J. Cholinergic blockade reveals a role for human hippocampal theta in memory encoding but not retrieval. eLife 14 (2026). Data: https://doi.org/10.5281/zenodo.23327706",
            "Data licence: CC BY 4.0."]
    dsd = {"Name": "Cholinergic blockade and human hippocampal theta: scopolamine/placebo bipolar hippocampal LFP epochs (Gedankien et al., zenodo:23327706)",
           "BIDSVersion": "1.10.0", "DatasetType": "raw", "License": "CC-BY-4.0",
           "Authors": ["Tamara Gedankien", "Jennifer Kriegel", "Erfan Zabeh", "David McDonagh", "Bradley Lega", "Joshua Jacobs"],
           "Acknowledgements": "Data released by the authors on Zenodo under CC BY 4.0; converted to private BIDS-iEEG draft (not uploaded/published).",
           "HowToAcknowledge": "Cite the Zenodo record doi:10.5281/zenodo.23327706.",
           "EthicsApprovals": ["Human intracranial recordings; IRB approval per the source study (not detailed in the Zenodo record metadata)."],
           "ReferencesAndLinks": refs, "DatasetDOI": "n/a",
           "GeneratedBy": [{"Name": "Gedankien/Lega preprocessing", "Description": "Bipolar-referenced hippocampal LFP, pre-segmented by the authors into 4.5-s epochs per condition, stored as numpy pickles.", "CodeURL": "n/a"},
                           {"Name": "convert_lega.py", "Description": "BIDS conversion: epochs concatenated per run with boundary events; restricted numpy-only unpickler used to load source pickles.", "CodeURL": "n/a"}],
           "SourceDatasets": [{"DOI": "10.5281/zenodo.23327706", "URL": "https://doi.org/10.5281/zenodo.23327706"}],
           "Keywords": ["SEEG", "hippocampus", "scopolamine", "placebo", "bipolar", "epoched", "associative recognition memory"]}
    dsd.pop("DatasetDOI")
    wjson(os.path.join(OUT, "dataset_description.json"), dsd)

    per = "\n".join(f"| sub-{r['sub']} | ses-{r['cond']} | {', '.join(r['source_files'])} | {r['n_channels']} | {r['n_epochs']} |" for r in REC)
    readme = f"""# Gedankien/Lega scopolamine bipolar hippocampal LFP epochs (zenodo:23327706)

IMPORTANT: PREPROCESSED, DISCONTINUOUS 4.5-s EPOCHS, not continuous recordings. Each run concatenates all epochs of
one subject/session in source array order; `epoch_start` events in `*_events.tsv` and BrainVision `New Segment`
markers mark every epoch boundary. Do not filter or analyse across epoch boundaries.

## Source
Zenodo record 23327706 (Gedankien, Lega et al.), CC BY 4.0: {len(subs)} subjects (UT### study codes), two drug
conditions (placebo, scopolamine), 4 recording blocks each, bipolar-referenced hippocampal depth-electrode LFP at
1000 Hz. One combination (placebo block 2, UT381) is absent from the publisher's own file set. Loaded with a
restricted numpy-only unpickler (no arbitrary code execution).

## Duplicate block files in the source (important)
The Zenodo record names 87 files `<condition>_block_<1-4>_UT<code>.pkl`, but within each subject and condition every
block file is byte-identical (same MD5, also listed by Zenodo itself): the record holds only {len(REC)} distinct arrays.
This draft therefore writes ONE run per subject and session (placebo / scopolamine) and lists the identical source
files per run below; {n_dup_files} duplicate files were not converted again. Each person and each array appears once.

## Content
- {len(subs)} subjects, 2 sessions each (placebo, scopolamine), {len(REC)} runs, {total_epochs} epochs total
  ({total_epochs * EPLEN / SFREQ / 3600:.2f} h of epoched signal).
- Each epoch is 4500 samples (4.5 s) at 1000 Hz. Units are microvolts (as provided in the release).
- Channel count (bipolar hippocampal pairs) varies by subject ({min(chan_count.values())}-{max(chan_count.values())}
  channels); channel names `hipNN` are assigned by this conversion (the release carries no contact labels).
- `behavioral.xlsx` (also in the Zenodo record) was fetched but not cross-referenced into events.tsv for this draft;
  events carry only `epoch_start` markers from the array structure.
- Missing combination: {', '.join(missing_expected) if missing_expected else 'none'}.

| subject | session | identical source files | channels | epochs |
|---|---|---|---|---|
{per}

## Overlap check with nm000598 (Seger/Lega/Ekstrom 2023, private NEMAR)
nm000598 (Zenodo 8058006, Seger/Lega/Ekstrom 2023, UT Southwestern) also has 11 patients from the Lega lab. Its
release labels patients 1-11 with monopolar hippocampal contacts; this record labels them UT316-UT389 with bipolar
pairs. Neither release carries a shared identifier, age, sex or date, so person overlap cannot be decided from the
files: treat it as POSSIBLE (same lab and site) until the authors confirm.

## Citation
Cite the Zenodo record doi:10.5281/zenodo.23327706.
"""
    open(os.path.join(OUT, "README"), "w").write(readme)
    with open(os.path.join(OUT, ".bidsignore"), "w") as f:
        f.write("STATUS.md\nsourcedata/\ncode/\n")
    cd = os.path.join(OUT, "code"); os.makedirs(cd, exist_ok=True)
    shutil.copyfile(os.path.abspath(__file__), os.path.join(cd, "convert_lega.py"))

    rep = dict(n_subjects=len(subs), n_runs=len(REC), n_epochs_total=total_epochs,
               hours_total=total_epochs * EPLEN / SFREQ / 3600, duplicate_block_groups=dup_report,
               n_duplicate_files_skipped=n_dup_files,
               chan_count_by_sub=chan_count, missing_expected=missing_expected,
               roundtrip_all_ok=all(r["roundtrip_ok"] for r in REC), runs=REC)
    wjson(os.path.join(cd, "conversion_report.json"), rep)
    wjson(os.path.join(D, "conversion_report.json"), rep)
    print("TOTAL_EPOCHS", total_epochs, "n_subjects", len(subs), "missing", missing_expected)
    print("CONVERT_OK" if rep["roundtrip_all_ok"] else "CONVERT_RT_FAIL")


if __name__ == "__main__":
    main()
