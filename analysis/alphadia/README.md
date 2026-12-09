# alphaDIA on the PXD028735 diaPASEF runs: patches for spectrum encoders

Research scripts, run by hand, with the data directories hard-coded. They
search diaPASEF runs of PXD028735 with alphaDIA 2.5.0 and cut, around every
identified precursor, a fragment x ion-mobility x retention-time patch of the
raw data, as training data for spectrum encoders. `train_membership.py` is a
first encoder sketch on those patches.

## Requirements

alphaDIA 2.5.0 in its own conda environment (Python 3.11), here
`/home/lukask/data/envs/alphadia-2.5.0`; it brings alphaRaw, alphaBase,
alphaPeptDeep, PyTorch and scikit-learn. A GPU is used for library prediction,
RT fine-tuning and the encoder (a GTX 1070 with 8 GB is enough); the search
itself runs on the CPU.

## Data layout

Under `/home/lukask/data/PXD028735/dia`:

    manifest.txt, fetch.sh   the six diaPASEF HYE runs (conditions A and B,
                             first injection of batches Alpha, Beta, Gamma);
                             fetch.sh downloads and unpacks them into d/
    d/<run>.d                Bruker .d folders
    slices/<run>_<a>-<b>.d   retention-time slices (slice_d.py)
    alphadia/                libraries, search outputs and logs
    patches/                 patch files and encoder runs

The DDA identifications used for RT are Quandenser's on the dda-PASEF runs of
the same samples (`dda_rt.py`: Percolator q <= 0.01, RT of the run's feature
linked to the consensus spectrum).

## Steps

1. `library.sh <dir>`: predict the library (`library.yaml`: trypsin with the
   Keil rule, as in the Tide index of `analysis/benchmark/search.sh`, no missed
   cleavages, fixed carbamidomethyl-C, charge 2-4, m/z 400-1200; about 7 min).
2. `tune_rt.py`: fine-tune alphaPeptDeep's RT model on the precursors
   identified in the DDA run of the same sample and predict every library
   precursor's RT in minutes of that run (held-out error: IQR -0.9 to +1.0 min,
   against -1.7 to +2.1 min for the pretrained model mapped by binned medians).
3. `run_slices.sh <run> <dda_run_idx> <library dir> <plan>` with
   `plan_A_Alpha_01.txt`: for each 15-min slice,
   * `slice_d.py` makes a slice of the .d folder (a copy of analysis.tdf with
     only the slice's frames, renumbered and with times shifted to start near
     0, next to a link to the original analysis.tdf_bin);
   * `slice_library.py` keeps the library precursors predicted within 5 min of
     the slice, at RTs relative to it, after adding the DIA run's lag behind
     the DDA run, measured in the neighbouring slice (`measure_lag.py`);
   * `search_slice.sh` runs alphaDIA (`search.yaml`) under a 16 GB cap;
   * `extract_patches.py` cuts the patches.
4. `patch_labels.py` labels the ion rows of a patch file and stores it as
   float16 arrays; `train_membership.py` trains the encoder sketch.

Why slices: alphaDIA loads a whole run uncompressed, about 6 bytes per detector
event, plus its transpose, and the 145-min A_Alpha_01 has 5.3 G events. The
15-min slice at 85-100 min (0.87 G events) needs 9 GB to load and 14.7 GB at
peak, and takes 3 h 10 min with 4
threads. Why the library is cut per slice: alphaDIA maps the library's RT range
linearly onto the data's, so a whole-gradient library on a slice puts
precursors at RTs ten times too far apart; it identified 16 precursors.

## Patches

`extract_patches.py` keeps alphaDIA's target precursors at q <= 0.01. Around
each precursor's apex (alphaDIA's RT and mobility) it takes +-8 DIA cycles
(+-15 s) and +-24 TIMS scans (+-0.02 1/K0), from the pushes whose quadrupole
window covers the precursor m/z. Each patch holds 64 ion rows, each a 49 x 17
(scans x cycles) map of summed intensity within 15 ppm:

* rows 0-11: the fragments alphaDIA scored (`frag.parquet`, its top 12 library
  fragments), at alphaDIA's calibrated m/z, with type, number, charge,
  predicted intensity and alphaDIA's correlation;
* the remaining rows: the most intense other centroids of the central +-2
  cycles and +-8 scans, unannotated.

The MS1 profiles of the first three isotopes are kept on the same grid.

## Results

A_Alpha_01, 85-100 min, first with a library digested by alphabase's
`trypsin`, which also cleaves before proline (so 12% of the DDA-identified
peptides, those with K or R before P, were missing): 11,663 precursors
(10,321 peptides) and 5,231 protein groups at 1% FDR. Of the 5,754 precursors
the DDA run identified in the same window (after the 4.3-min lag), 65% were
found; 92% of those in the library. The patches: 11,990 targets, 11.7
alphaDIA fragments and 52 unannotated rows per precursor; the summed fragment
signal is centred within 1 scan and 0.2 cycles.

All of A_Alpha_01 with the Keil-rule library (`run_slices.sh`, 7-8 Dec
2026); precursors and protein groups at 1% FDR, as alphaDIA reports them, and
patches (targets at q <= 0.01):

| slice (min) | lag (min) | library | precursors | proteins | patches | search | peak RSS |
|---|---|---|---|---|---|---|---|
| 25-40 | 2.80 | 172,402 | 4,269 | 2,874 | 4,401 | 1:22 | 7.2 GB |
| 40-55 | 3.29 | 217,317 | 8,935 | 4,752 | 9,165 | 1:37 | 10.4 GB |
| 55-70 | 3.75 | 270,130 | 11,869 | 5,554 | 12,172 | 1:41 | 11.6 GB |
| 70-85 | 4.06 | 317,002 | 11,849 | 5,306 | 12,277 | 2:10 | 14.4 GB |
| 85-100 | 4.32 | 333,445 | 12,897 | 5,531 | 13,270 | 3:29 | 13.9 GB |
| 100-115 | 4.63 | 288,723 | 11,719 | 5,163 | 11,976 | 2:34 | 12.2 GB |
| 115-130 | 5.24 | 212,976 | 10,778 | 5,047 | 11,063 | 4:06 | 12.2 GB |
| 130-145 | 5.91 | 234,071 | 4,969 | 2,550 | 5,155 | 1:39 | 8.4 GB |

79,479 patches in all, from 19 h of searching. The new library adds 11% of
precursors at 85-100 and 13% of those shared with the DDA run (4,418 against
3,922). The first 25 min hold almost no peptides: 0.03 G events, and 75 of
the DDA run's identifications; alphaDIA stops on 10-25 with too few
identifications to calibrate. The lag behind the DDA run grows from 2.8 to
5.9 min along the gradient.

## Encoder sketch: which ions of a patch belong to the precursor

`patch_labels.py` sorts the ion rows of the 85-100 min patches by what
explains their m/z: alphaDIA's scored fragments (140,341 rows); other b or y
ions of the peptide, charge 1-2, mono or +1 isotope (22,438; 3.6% of the
unannotated rows, against 0.6% for theoretical ions shifted by whole multiples
of 1.0005, so about 5 in 6 are real); a ions, H2O/NH3 losses and the precursor
(26,306; 4.2% against 1.2%); and unexplained (577,748).

`train_membership.py` encodes each ion row as four 49 x 17 maps (the ion's and
the three MS1 isotopes', each scaled to its maximum) with a small CNN, adds
the ion's intensity and m/z, and runs a two-layer transformer over the 64 ions
of a patch to give each a logit. It is trained on alphaDIA's fragments against
the unexplained ions only; precursors are split by peptide sequence 80/10/10
(9,593 / 1,198 / 1,199). 15 epochs take 10 min on a GTX 1070.

Test-set ROC AUC against the unexplained ions:

| ions | model | model without m/z | MS1 correlation | m/z only |
|---|---|---|---|---|
| alphaDIA's fragments | 0.992 | 0.991 | 0.691 | 0.839 |
| other b/y ions (not trained on) | 0.908 | 0.905 | 0.848 | 0.763 |
| a ions, losses, precursor | 0.771 | 0.781 | 0.804 | 0.349 |

MS1 correlation is the product of the ion's RT-profile and IM-profile
correlations with the monoisotopic MS1 peak, the best of the variants tried;
m/z only is a gradient-boosted classifier on the ion's m/z, its ratio to the
precursor m/z and the charge.

The first row overstates what the model learnt: alphaDIA's fragments were
chosen from the library and the unexplained ions as the most intense centroids
of the patch centre, so the two differ by selection as well as by origin
(though not by m/z: the model does as well without it). The second row
compares ions selected the same way, and there the model gains over profile
correlation (0.908 against 0.848). It does not on the third row, ion types it
never saw as positives. The unexplained ions co-elute with the precursor by
construction, which is why correlation with the MS1 peak separates them so
poorly; many will be fragments of co-eluting peptides.

At p > 0.5, the model keeps 12.4 ions per precursor: 90% of alphaDIA's
fragments, 44% of the other b/y ions, 12% of the a ions, losses and precursor
ions, and 1.6% of the unexplained ions, which make up 6.1% of the ions kept.
Those cleaned pseudo-spectra are what a DDA spectrum encoder could take as
input.

### Trained on all slices

The same model trained on the patches of all eight slices (`patch_labels.py`
on each, then `train_membership.py` with the eight label dirs): 928,227
alphaDIA fragments, 168,792 other b/y ions (4.1% of the unannotated rows,
against 0.5-0.8% for shifted ions per slice), 177,747 a ions, losses and
precursor ions, and 3,808,101 unexplained. Precursors split by sequence
63,540 / 7,982 / 7,957; 15 epochs take 67 min, at 10.8 GB peak RSS.

| ions | model | model without m/z | MS1 correlation | m/z only |
|---|---|---|---|---|
| alphaDIA's fragments | 0.996 | 0.993 | 0.689 | 0.805 |
| other b/y ions (not trained on) | 0.921 | 0.923 | 0.853 | 0.739 |
| a ions, losses, precursor | 0.768 | 0.781 | 0.802 | 0.371 |

Seven times the data raises the b/y row from 0.908 to 0.921 (on different
test peptides), and m/z still adds nothing to it. The model gains over MS1
correlation in every slice, by 0.07 (25-40 min: 0.893 against 0.820) to
0.05 (85-100: 0.924 against 0.871). At p > 0.5 it keeps 12.5 ions per
precursor: 93% of alphaDIA's fragments, 41% of the other b/y ions, 12% of
the a ions, losses and precursor, and 1.1% of the unexplained ions, which
make up 4.2% of the ions kept (5.6% without m/z).
