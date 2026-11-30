# biosaur2 as Quandenser's feature detector, measured

Question: can biosaur2 replace Dinosaur in the pipeline, on Orbitrap without
losses and on timsTOF where Dinosaur cannot go?

Scripts are in `benchmark/`. Data and search outputs live outside the
repository, under `/home/lukask/data/PXD002370` and
`/home/lukask/data/PXD039875`.

---

## Orbitrap: PXD002370 (UPS1 in yeast, 9 runs)

UPS1 spiked at 25, 10 and 5 fmol (conditions C, D, E; three runs each) into a
yeast background. True log2 ratios are C/E 2.32, D/E 1.00 and yeast 0. Each
variant ran the whole pipeline. Its consensus spectra were searched with Crux
Tide and Percolator (`benchmark/search.sh`; UPS1 + reviewed yeast, 20 ppm,
0.02 Th bins). Quantities come from `benchmark/ups_ratios.py`: the mean log2
intensity per condition of each identified feature group (q ≤ 0.01).

| feature detector | features / run | consensus spectra | PSMs at 1% | id. feature groups | yeast C/E sd | yeast D/E sd | UPS C/E error | UPS D/E error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Dinosaur | 104,054 | 101,540 | 25,761 | 11,954 | 0.32 | 0.22 | +0.56 | +0.13 |
| biosaur2 2e7c9a1 (released) | 114,761 | 91,864 | 24,511 | 11,325 | 0.43 | 0.34 | +0.30 | −0.01 |
| fix/known-issues caa800e | 112,486 | 91,657 | 24,564 | 11,323 | 0.40 | 0.31 | +0.32 | +0.00 |
| caa800e, `-iuse -1` | 112,486 | 91,387 | 24,571 | 11,307 | 0.36 | 0.27 | +0.58 | +0.14 |
| feat/hill-gaps 03ed8d5, `-hill_max_missing 1` | 72,430 | 93,285 | 24,507 | 11,394 | 0.30 | 0.21 | +0.30 | +0.02 |

"sd" is the robust standard deviation of yeast log2 ratios, so lower is more
precise. "error" is the median UPS1 log2 ratio minus the true ratio, so closer
to 0 is more accurate.

* **Gap bridging makes biosaur2's quantification as good as Dinosaur's or
  better.** Released biosaur2 ends a hill at the first scan in which the peak
  is missing. Its features were a median 3 s wide, against Dinosaur's 14 s.
  Letting a hill bridge one missing scan widens them to 17 s, and the yeast
  spread drops to Dinosaur's level (0.21 vs 0.22). UPS1 ratios keep
  biosaur2's smaller compression (+0.30 vs +0.56).
* **Summing isotopes (`-iuse -1`) is the wrong lever.** It recovers part of
  the precision but gives up the accuracy advantage.
* **Identifications stay about 5% below Dinosaur for every biosaur2
  variant.** Wider features raised the share of MS2 precursors inside a
  feature (`benchmark/precursor_match.py`) from 47.9% to 50.1%, against
  52.9% for Dinosaur. PSMs did not move. The gap is in the consensus
  spectra (93k vs 102k), and the next place to look is how many precursor
  candidates each MS2 spectrum gets: 1.3–1.5 mass-charge states per spectrum
  with biosaur2 against 1.8 with Dinosaur.
* **The monoisotopic rescue is not worth it.** Moving features that biosaur2
  places one isotope high shifted 615 of 119,227 features and gained
  0.1 points of precursor coverage (branch `exp/mono-rescue`, experiment
  only).

---

## timsTOF: PXD039875 (plasma, dda-PASEF)

Six plasma runs on the same gradient (4324, 4342, 4353, 4403, 4448, 4471),
about 59,000 PASEF precursors each. The method is a short one
(`RAH_short_method`): each run lasts 11.5 min, and 90% of features have
their apex between 3.2 and 11.2 min. The Orbitrap runs above span 12–131 min. Features came from biosaur2 caa800e;
Quandenser ran with `--max_missing 2 --target_search_threshold 1.0`. The
pipeline finished, but two stages that work on Orbitrap fail here.

### Match-between-runs finds almost nothing

| | features / run | links at q < 0.02, first run pairs | feature-group rows |
|---|---:|---:|---:|
| PXD002370, Dinosaur | 104k | 10,000–78,000 | 1,175,909 |
| PXD039875, biosaur2 | 600k–750k | 0–1,201 | 7,878 |

biosaur2 reports six times more features per run on PASEF data than either
detector does on Orbitrap, packed into an eight-minute window. In run 4324,
42% of them span two MS1 frames, and 94% are narrower than 5 s.

RT alignment itself works: every run pair has 15,600–25,900 alignment pairs
and a combined RMSE of 0.17–0.24 min. Quandenser searches for a feature's
partner within `--align_rtime_tol` (10) times that RMSE, 2–4 min, and within
`--align_mz_tol` (20 ppm). On an Orbitrap run that window is a small slice
of a two-hour gradient. Here it is a third of the run. Decoy candidates (the
same window at m/z + 5.0025) are then almost as common as real ones.

The table shows the share of features in one run that have a candidate
partner in the next, from `ft_density.py`. It was run on 4324 → 4342
(biosaur2 03ed8d5) and on PXD002370 C-R1 → C-R2 (Dinosaur).

| tolerance | Orbitrap: target | decoy | PASEF: target | decoy |
|---|---:|---:|---:|---:|
| 20 ppm, ±3 min | 78% | 24% | 95% | 93% |
| 10 ppm, ±1 min | 70% | 5% | 76% | 72% |
| 10 ppm, ±1 min, 1/K0 ±0.03 | | | 47% | 39% |

Tighter m/z and RT tolerances do not fix it. Neither does a feature filter.
Keeping the 50,000 most intense features per run, or those spanning eight
or more frames, still leaves 55–66% decoy candidates at the default
tolerances. Only ion mobility combined with tight tolerances separates true
from random partners, and Quandenser's matching does not read ion mobility.

### MaRaCluster clusters PASEF spectra much less readily

Quality is scored with identifications of the raw spectra
(`benchmark/cluster_ids.py`). Over pairs of spectra identified as the same
peptide and charge, it reports the share that MaRaCluster puts in one
cluster ("sensitivity"). Over identified pairs that share a cluster, it
reports the share carrying different peptides ("impurity").

PASEF identifications come from Tide + Percolator against reviewed human
proteins (20 ppm, 0.02 Th bins). The search was killed by the 16 GB container
limit in the fifth file, so the scores use the four runs searched in full:
14,159 identified spectra. The search and the threshold sweep are
`/home/lukask/data/PXD039875/pasef_search.sh`.

| clustering | threshold | Orbitrap: singletons | sensitivity | impurity | PASEF: singletons | sensitivity | impurity |
|---|---|---:|---:|---:|---:|---:|---:|
| inside Quandenser | 1e-10 | 16.8% | 54.0% | 7.0% | 77.2% | 25.2% | 0.45% |
| MaRaCluster alone | 1e-15 | | | | 87.1% | 21.8% | 0.02% |
| MaRaCluster alone | 1e-10 | 10.7% | 64.7% | 0.22% | 79.9% | 30.9% | 0.03% |
| MaRaCluster alone | 1e-7 | | | | 71.9% | 38.7% | 0.04% |
| MaRaCluster alone | 1e-5 | 7.4% | 79.3% | 0.65% | 63.0% | 46.4% | 0.04% |
| MaRaCluster alone | 1e-3 | 5.3% | 88.8% | 1.81% | 47.5% | 57.2% | 0.04% |

The Orbitrap identifications are the same kind of search on PXD002370's nine
raw runs (149,760 spectra at q ≤ 0.01, a 28% identification rate).

Inside Quandenser a spectrum enters one clustering per precursor candidate
(mass-charge state) it gets from the features. A co-isolated second peptide
therefore puts it in a cluster with that peptide's spectra. This is why
impurity reads higher there (7.0% on Orbitrap) than for MaRaCluster alone,
and it is not necessarily an error.

PASEF MS2 spectra have a median of 134 peaks, against 304 on the Orbitrap.
Under identical MaRaCluster settings, same-peptide PASEF spectra cluster at
half the Orbitrap rate (31% vs 65% at 1e-10). Standalone MaRaCluster does no
better than Quandenser on PASEF, so the feature assignment is not the cause:
the spectra rarely reach significance. Loosening the threshold to 1e-3
brings PASEF to roughly what the Orbitrap gets at the default 1e-10.
Impurity among identified PASEF spectra stays below 0.1%. That is a floor:
unidentified spectra are noisier and are not scored. On the Orbitrap,
impurity rises from 0.2% to 1.8% over the same range. The pipeline
already exposes the threshold as `--maracluster_pvalue_cutoff`.

---

### Rerun with gap bridging and p ≤ 1e-5

The same six runs with biosaur2 03ed8d5, `-hill_max_missing 1` and
`--maracluster_pvalue_cutoff -5` (`/home/lukask/data/PXD039875/chain7.sh`):

| | first run | rerun |
|---|---:|---:|
| features / run | 597k–754k | 526k–675k |
| precursors of run 4324 inside a feature | 52.1% | 54.7% |
| spectra in singleton clusters | 77.2% | 55.6% |
| same-peptide pairs clustered (impurity) | 25.2% (0.45%) | 35.5% (0.75%) |
| consensus spectra | 21,554 | 32,742 |
| links at q < 0.02, first run pairs | 0–1,201 | 0–613 |
| feature-group rows | 7,878 | 12,599 |

Clustering and consensus spectra improve as the threshold sweep predicted.
Inside Quandenser the gain is smaller than for MaRaCluster alone (35.5% vs
46.4%). Match-between-runs stays broken, for the reasons above.

### Ion mobility in feature matching

`--align_im_tol` (commit e10e222) makes Quandenser require a feature's
partner to lie within that 1/K0 tolerance and gives Percolator the 1/K0
difference as a feature. Two runs (4324 → 4342, biosaur2 03ed8d5,
p ≤ 1e-5), first matching direction:

| settings | candidate pairs, target : decoy | links at q < 0.02 |
|---|---:|---:|
| 20 ppm, 10 RMSE, no ion mobility (old and new build) | 669,716 : 596,004 | 0 |
| 20 ppm, 10 RMSE, 1/K0 ± 0.03 | 534,630 : 459,294 | 0 |
| 10 ppm, 3 RMSE, 1/K0 ± 0.03 | 312,957 : 250,509 | 0 |

With the option unset, the new build's feature groups, link PSMs and
consensus spectra are byte-identical to the old build's. On these
11.5-min runs, ion mobility does not rescue matching: random partners
remain almost as common as real ones, as the density table predicted.

---

## timsTOF: PXD028735 (HYE, dda-PASEF, 120-min gradient)

Six timsTOF Pro runs of two human/yeast/E. coli mixtures (A, B; three runs
each), with a 120-min gradient and 371k MS2 spectra per run. True log2 A/B
ratios are human 0, yeast +1 and E. coli −2. The data and the run script are
under `/home/lukask/data/PXD028735` (`chain11.sh`). Settings:
- biosaur2 03ed8d5 with `-hill_max_missing 1`, 20-min RT chunks, and features
  of at least six MS1 scans (`--biosaur2_min_scans 6`: 960k–977k features
  per run, against 1.78M unfiltered);
- `--maracluster_pvalue_cutoff -5`, `--max_missing 2`,
  `--consensus_files_per_batch 2`, Percolator 4.0.

Searches are `benchmark/search.sh` against human + yeast + E. coli. Ratios come
from `benchmark/hye_ratios.py`.

### Memory

The first attempt was killed at 32 GB in the consensus step. Two changes
brought Quandenser's peak down to 16.9 GB (2 h 51 min on 4 CPUs):
- Quandenser frees its matching state before that step (f02a13c).
- `--consensus_files_per_batch 2` keeps two runs' clustered spectra in
  memory instead of all six.

Percolator 4.0 (e7d7010) made feature matching more than ten times faster.
biosaur2 needed 9.5 GB and about 56 min per run.

Tide 4.1 does not release memory while it searches. A file of 200,000
consensus spectra took more than 16 GB, so `search.sh` now searches each
consensus file separately (dc854fd).

### Ion mobility in feature matching works on a long gradient

| | no ion mobility | `--align_im_tol 0.03` |
|---|---:|---:|
| links at q < 0.02, first run pairs | 10,371–22,697 | 20,669–82,817 |
| feature-group rows | 513,324 | 1,745,656 |
| consensus spectra | 741,230 | 2,011,165 |
| PSMs at 1% FDR | 44,414 | 101,836 |
| distinct peptides at 1% FDR | 14,747 | 35,158 |
| identified feature groups (peptides) | 13,781 | 32,856 |
| ... quantified in all six runs | 4,050 | 20,402 |
| human A/B, median (robust sd) | −0.15 (0.41) | −0.17 (0.39) |
| yeast A/B, expected +1 | +1.08 (0.55) | +1.01 (0.55) |
| E. coli A/B, expected −2 | −2.42 (0.83) | −2.39 (0.87) |

Unlike on the 11.5-min PXD039875 runs, ion mobility pays off here. It
raises the number of identified, quantified peptides 2.4-fold and leaves
ratio accuracy unchanged.

### Why so few consensus spectra are identified

Only 5–6% of consensus spectra are identified. As a baseline, run A_Alpha_01's
raw MS2 spectra were searched with the same settings, using the instrument's
precursor m/z and charge (`benchmark/pasef_extract_ms2.py`,
`benchmark/search_raw.sh`). That identifies 105,537 of 370,909 spectra
(28.5%) and 42,134 distinct peptides from this run alone. The spectra and
the search are therefore not the problem.

`benchmark/pasef_candidates.py` and `benchmark/pasef_trace_spectra.py`
follow that run's spectra through Quandenser:

| A_Alpha_01, 370,909 MS2 spectra | no ion mobility | `--align_im_tol 0.03` |
|---|---:|---:|
| precursor candidates per spectrum, median | 10 | 10 |
| instrument precursor among the candidates | 67.0% | 67.0% |
| spectra in clusters without a consensus spectrum | 27.8% | 6.5% |
| consensus spectra per cluster, mean over spectra | 1.6 | 4.1 |
| a consensus spectrum carries the instrument precursor | 24.5% | 55.2% |
| cluster identified | 13.1% | 29.5% |
| of the 105,537 raw identifications: cluster identified | 32.4% | 72.5% |

Three steps lose spectra:

1. **Candidate assignment ignores ion mobility and the instrument's charge.**
   Quandenser gives a spectrum every feature whose m/z lies inside the
   isolation window and whose RT span covers the spectrum
   (`src/SpectrumFiles.cpp`). With nearly a million features per run, that is
   a median of ten candidates. 35% of candidates are singly charged, whereas
   the instrument assigns charge 1 to only 5% of precursors. Requiring the
   feature's 1/K0 to lie within 0.05 of the spectrum's halves the number of
   candidates (median 5) and keeps the true one almost as often (65.3%
   against 67.0%).
2. **The instrument's precursor is no candidate for a third of spectra.** For
   18% of the spectra the raw search identifies, no feature matches the
   precursor's charge and m/z (±30 ppm).
3. **A consensus spectrum's precursors come only from feature groups.** For
   each cluster, Quandenser keeps the feature groups linked to its spectra
   that are present in at least four of six runs (`--max_missing 2`) and
   within 0.5 of the best summed log intensity (`src/FeatureGroups.cpp`,
   `src/ConsensusMerger.cpp`). A precursor that is not matched across runs
   gets no consensus spectrum. Without ion mobility, this costs 42.7% of all
   spectra: their true precursor is a candidate, but it is in no feature
   group (`benchmark/pasef_lost_precursor.py`). Losing the intensity
   contest costs only 1.2%.

The consensus spectra that are written carry many wrong precursors, mostly
intense singly charged ions present in every run. 31% of consensus spectra
are charge 1 without ion mobility and 24% with it. Without ion mobility,
2.5% of the charge-1 ones are identified. That is why the identification rate per consensus
spectrum stays at 5–6% even after ion mobility doubles the identifications.

Two smaller points:
- **Mass accuracy.** Precursor mass errors of the identified peptides centre
  on +8.5 ppm, and 90% lie between +1 and +16 ppm. The ±20 ppm search window
  therefore cuts off only the far tail.
- **Peptide masses in Crux output.** Crux reports peptide masses without
  cysteine carbamidomethylation, so mass errors must be computed on
  peptides without C.

### Ion mobility and the instrument's precursor in candidate assignment

Most of step 2 is short feature spans. biosaur2's features span a median of
0.26 min. For 15.6% of the spectra the raw search identifies, a feature
with the instrument's precursor m/z and charge exists, but its span misses
the spectrum. For 1.9%, the instrument gave no charge, and for 0.4% there
is no such feature at all.

Commit 03a4160 adds two options:
- **`--precursor-im-tol`** makes a spectrum's candidates agree with its
  1/K0 as well.
- **`--instrument-precursor-rt-tol`** applies when no candidate has the
  instrument's charge and m/z (20 ppm). It adds the feature that has them
  and lies closest in retention time, at most this many minutes outside its
  span. Failing that, it adds the instrument's precursor itself, which only
  places the spectrum in clustering.

The im03 run was repeated with `--precursor_im_tol 0.05
--instrument_precursor_rt_tol 0.5` (`chain12.sh`; image
`localhost/quandenser:p4c`):

| | im03 | im03 + both options |
|---|---:|---:|
| Quandenser wall time | 10,545 s | 7,942 s |
| consensus spectra | 2,011,165 | 989,888 |
| of which charge 1 | 24.2% | 2.8% |
| PSMs at 1% FDR | 101,836 | 96,018 |
| consensus spectra identified | 5.1% | 9.7% |
| distinct peptides | 35,158 | 33,030 |
| identified feature groups | 32,856 | 30,884 |
| quantified in all 6 runs | 20,402 | 16,540 |
| human / yeast / E. coli A/B | −0.17 / +1.01 / −2.39 | −0.16 / +1.01 / −2.37 |

| A_Alpha_01 | im03 | im03 + both options |
|---|---:|---:|
| consensus carries true precursor | 55.2% | 54.4% |
| cluster identified | 29.5% | 28.8% |
| of raw IDs: cluster identified | 72.5% | 71.4% |

Half as many consensus spectra are written, and twice as many of them are
identified. The identifications themselves do not rise. One reason is that
the same spectrum-to-feature links also feed the retention-time alignment
(`MaRaClusterIO::parseClustersForRTimePairs`), and the alignment got worse:
- **Alignment rmse.** Quandenser's alignment rmse rose for every run pair
  involving B_Alpha_01, for example from 1.55 to 1.92 for A_Beta_01 vs
  B_Alpha_01.
- **Matching.** One of the first feature-matching steps failed: Percolator
  found no positives in its initial direction and kept 769 links where im03
  had kept 48,114. That pair's links are therefore missing, which is likely
  part of why fewer peptides are quantified in all six runs.

`benchmark/pasef_rtpairs.py` rebuilds the retention-time pairs for
A_Gamma_01 vs B_Alpha_01 from the spectrum-to-feature maps:

| A_Gamma_01 vs B_Alpha_01 | pairs | robust sd | 90th / 99th percentile \|residual\| |
|---|---:|---:|---:|
| im03 | 4,760,221 | 0.26 min | 0.74 / 16.5 min |
| new, features covering the spectrum | 1,692,181 | 0.25 min | 1.57 / 34.4 min |
| new, pairs with a fallback feature | 104,182 | 0.72 min | 13.5 / 76.2 min |

Two things are visible:
- **Fallback features add wrong pairs.** They are 2.4% of links but give
  pairs far off the alignment.
- **The ion-mobility filter removes good pairs.** Pairs fall by 64%. These
  are mostly co-isolated ions, which are real retention-time anchors, so
  outliers make up more of what remains.

(Feature spans are single precision. Comparing them with spectrum times in
double precision wrongly flags 5.8% of links as missing their spectrum.)

The chunked search (`search.sh`, 50,000 spectra per Tide call) peaked at
13 GB for Tide and 13 GB for Percolator.

#### The options in the consensus clustering only

Commit 66cb8da applies both options only to the second MaRaCluster run,
whose clusters make the consensus spectra, and to the links from features to
those clusters. The first run, whose links give the retention-time pairs,
keeps the original candidates. With neither option set the output is
unchanged: the feature groups and consensus spectra are byte-identical on
the test profile, and on two PXD002370 runs with the targeted search on.

The same im03 settings were rerun with both options (`chain13.sh`; image
`localhost/quandenser:p4d`). Its alignment and feature matching are
identical to im03's, so the difference below is the candidate rules alone:

| | im03 | options everywhere | options in consensus clustering |
|---|---:|---:|---:|
| Quandenser wall time | 10,545 s | 7,942 s | 8,582 s |
| consensus spectra | 2,011,165 | 989,888 | 1,143,478 |
| of which charge 1 | 24.2% | 2.8% | 3.4% |
| PSMs at 1% FDR | 101,836 | 96,018 | 105,828 |
| consensus spectra identified | 5.1% | 9.7% | 9.3% |
| distinct peptides | 35,158 | 33,030 | 36,408 |
| identified feature groups | 32,856 | 30,884 | 34,076 |
| quantified in all 6 runs | 20,402 | 16,540 | 20,588 |
| human / yeast / E. coli A/B | −0.17 / +1.01 / −2.39 | −0.16 / +1.01 / −2.37 | −0.17 / +1.00 / −2.39 |

| A_Alpha_01 | im03 | options everywhere | options in consensus clustering |
|---|---:|---:|---:|
| consensus carries true precursor | 55.2% | 54.4% | 59.9% |
| cluster identified | 29.5% | 28.8% | 30.8% |
| of raw IDs: cluster identified | 72.5% | 71.4% | 76.2% |

Applied to the consensus clustering alone, the options write 43% fewer
consensus spectra and identify 4% more PSMs, 3.6% more distinct peptides and
3.7% more feature groups. The number quantified in all six runs is about
the same, and the ratios are unchanged.

The pipeline publishes the first run's clusters
(`maracluster/Quandenser.clusters_p5.tsv`). The consensus scan numbers refer
to the second run's clusters, which now differ from the first run's, so the
A_Alpha_01 trace uses the second run's file from the work directory. They
also differ whenever the targeted search is on.

### Next

1. Run each option alone in the consensus clustering to see which one gives
   the gain.
2. Search with one missed cleavage and Met oxidation. The index here allows
   neither, whereas the dataset paper allowed one missed cleavage.
