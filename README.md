[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000616-blue)](https://doi.org/10.82901/nemar.nm000616)

# Cholinergic blockade reveals a role for human hippocampal theta in memory encoding but not retrieval

This dataset is a derivative: hippocampal local field potentials (LFP) from depth electrodes, bipolar-referenced and already cut into 4.5-s epochs by the original authors, converted to BIDS iEEG. It is not continuous raw data.

It holds 11 participants, 2 sessions each (`placebo`, `scopolamine`), 22 recordings, 5,143 epochs and 6.43 h of epoched signal, sampled at 1000 Hz, in microvolts.

**Epoch boundaries.** Each recording joins all epochs of one participant and session in source array order. An `epoch_start` event in `*_events.tsv` and a `New Segment` marker in the BrainVision marker file give the start of every epoch. Do not filter or analyse across these boundaries.

## Source

- Data: Gedankien T, Kriegel J, Zabeh E, McDonagh D, Lega B, Jacobs J. Zenodo record 23327706, published 2026-10-13. https://doi.org/10.5281/zenodo.23327706 (CC BY 4.0)
- Paper: Gedankien et al. (2026), eLife 14. https://doi.org/10.7554/eLife.108972

Please cite both when you use the data.

## Study

Epilepsy patients with implanted depth electrodes did an associative recognition memory task in two randomized, double-blind sessions, one with scopolamine and one with placebo (saline). They studied word pairs, did a math distractor, and then judged whether each test pair was intact, rearranged or new. The paper reports 12 participants; the Zenodo record has signal files for 11.

According to the paper, the signal was sampled at 1 kHz on a Nihon Kohden 2100 clinical system under a bipolar montage with adjacent electrodes as reference.

The paper also reports exclusions that matter for reuse:

- a kurtosis threshold of 4 was applied to each trial to exclude abnormal events and interictal activity;
- subject 3 was left out of the electrophysiological analyses because of a problem with the trigger pulses;
- subjects 8, 10 and 11 were left out of the behavioral and electrophysiological analyses because of logfile errors.

The paper numbers its subjects, while the Zenodo signal files use study codes. The signal files do not link the two, but `behavioral.xlsx` in the same Zenodo record lists a subject number beside the study code for nine participants: eight of the 11 with signal files, and one without. Three participants with signal files have no rows in it. Check that workbook on Zenodo before you apply the exclusions above. The signal files also do not say whether the kurtosis threshold was already applied to the deposited epochs. All 11 participants with signal files are included here.

| label | meaning |
|---|---|
| `ses-placebo` | session with placebo (saline) |
| `ses-scopolamine` | session with scopolamine |
| `task-assocrecog` | associative recognition memory task (encoding and retrieval) |

## What was converted

The Zenodo record names 87 signal files, one per condition, block and participant (one block file is missing upstream). Within each participant and condition all block files are byte-identical, so the record holds only 22 distinct arrays. Each array is stored here once, as one recording. Because the block files are identical, blocks cannot be told apart in this dataset.

The conversion did not filter, resample or re-reference the signal. Values were stored as 32-bit floats and read back to check them against the source. The conversion script and its report are in `code/`. An automatic signal quality report is in `derivatives/neuralreport/`.

Not included:

- the original signal files, which are Python pickles; download them from Zenodo if you need them;
- `behavioral.xlsx` from the same record; it was not converted, so the events have no trial types, encoding/retrieval labels or responses;
- electrode coordinates and contact labels, which the signal files do not carry. Channel names (`hip01`, `hip02`, ...) were assigned by the conversion.

| participant | session | channels | epochs |
|---|---|---|---|
| sub-UT316 | ses-placebo | 5 | 240 |
| sub-UT316 | ses-scopolamine | 5 | 239 |
| sub-UT325 | ses-placebo | 8 | 240 |
| sub-UT325 | ses-scopolamine | 8 | 240 |
| sub-UT350 | ses-placebo | 10 | 240 |
| sub-UT350 | ses-scopolamine | 10 | 240 |
| sub-UT357 | ses-placebo | 9 | 240 |
| sub-UT357 | ses-scopolamine | 9 | 240 |
| sub-UT360 | ses-placebo | 10 | 240 |
| sub-UT360 | ses-scopolamine | 10 | 240 |
| sub-UT367 | ses-placebo | 10 | 240 |
| sub-UT367 | ses-scopolamine | 10 | 240 |
| sub-UT372 | ses-placebo | 4 | 240 |
| sub-UT372 | ses-scopolamine | 4 | 209 |
| sub-UT377 | ses-placebo | 6 | 240 |
| sub-UT377 | ses-scopolamine | 6 | 239 |
| sub-UT381 | ses-placebo | 6 | 240 |
| sub-UT381 | ses-scopolamine | 6 | 240 |
| sub-UT385 | ses-placebo | 11 | 176 |
| sub-UT385 | ses-scopolamine | 11 | 240 |
| sub-UT389 | ses-placebo | 7 | 200 |
| sub-UT389 | ses-scopolamine | 7 | 240 |

## Possible participant overlap

Another public dataset from the same laboratory and hospital (Seger, Lega and Ekstrom 2023, https://doi.org/10.5281/zenodo.8058006) also has 11 patients. The files do not show whether some people took part in both studies, so do not count the two groups as distinct people without asking the authors.

## Ethics

From the paper: "All participants provided written informed consent to participate in the study and for the publication of the results. The study protocol was approved by the IRB of Human Subjects Research of the UTSW prior to data collection." (UTSW: University of Texas Southwestern Medical Center.)

## License

CC BY 4.0, the license of the Zenodo record. See `LICENSE`.
