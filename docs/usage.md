# Usage

## Quick start

```bash
nextflow run statisticalbiotechnology/quandenser-again \
    -profile docker \
    --input samplesheet.csv \
    --outdir results
```

Requirements: Nextflow ≥ 23.10 and one of Docker, Singularity, Apptainer or
Podman. Nothing else. In particular you do not need a compiler, Java, Maven,
Boost or ProteoWizard on the host.

To check the plumbing before committing real data to it:

```bash
nextflow run statisticalbiotechnology/quandenser-again -profile test,docker --outdir results
```

That downloads three small public mzML files and runs the real tools on them,
through to feature groups and consensus spectra. Two settings in
`conf/test.config` accommodate the size of that dataset rather than
representing advice for a real analysis; both are explained where they are
set.

## Samplesheet

A CSV with a header. `sample` and `mzml` are required; `condition` is needed
only if you intend to run Triqler.

```csv
sample,mzml,condition
control_1,/data/control_1.mzML,control
control_2,/data/control_2.mzML,control
treated_1,/data/treated_1.mzML,treated
treated_2,/data/treated_2.mzML,treated
```

| Column | Required | Meaning |
|---|---|---|
| `sample` | yes | Run name. Must be unique. |
| `mzml` | yes | Path or URL to a peak-picked mzML file. |
| `condition` | for Triqler | Experimental group. Defaults to `A`. |

Two constraints that come from Quandenser itself:

- **At least two runs.** Quandenser aligns runs against each other and refuses
  to work with fewer than two.
- **Base names must be unique.** `/a/run.mzML` and `/b/run.mzML` in the same
  samplesheet will not work, because Quandenser keys its intermediate files on
  the file stem. The pipeline stops with an explicit error rather than letting
  one silently overwrite the other.

The mzML files must be peak-picked (centroided) on **both** MS1 and MS2 level.
Quandenser does not do this for you, and neither does this pipeline. With
ProteoWizard's `msconvert` that is `--filter "peakPicking true 1-"`.

### A note on retention-time units

Either unit is valid in mzML and the file records which it means in
`unitName`. Quandenser reads the number and ignores the unit, while Dinosaur
always reports minutes, so a file declaring seconds matches no features at
all: every MS2 scan is dropped for having no precursor and the run fails with
`could not find any ms2 spectra in the input files`, which is not what went
wrong.

The pipeline detects the unit and converts the feature file to match, so
either kind of file works. This only applies on the default path, where
feature detection is a separate step; with `--parallel_feature_detection
false` Quandenser runs Dinosaur itself and the problem is untouched. See
`docs/modularization.md`.

## timsTOF data

Dinosaur cannot read ion mobility, so timsTOF runs need biosaur2 for MS1
feature detection:

```bash
nextflow run . -profile docker --input pasef.csv \
    --feature_detector biosaur2 --target_search_threshold 1.0
```

`--target_search_threshold 1.0` skips Quandenser's targeted match-between-runs
search, which would call Dinosaur on the timsTOF file; feature-to-feature
matching between runs is unaffected.

Each run needs two mzML files from the same `.d`: one for biosaur2 with raw MS1
peaks and a per-peak ion-mobility array, and one for Quandenser with the PASEF
MS2 spectra. `tdf2mzml` converts both on Linux, using Bruker's SDK:

```bash
tdf2mzml -i run.d --ms1_type raw --ion_mobility array --compression zlib -o run.ms1im.mzML
tdf2mzml -i run.d --ms1_type centroid --ion_mobility none --compression zlib -o run.mzML
```

(`docker.io/mfreitas/tdf2mzml:0.6.1_noentry`.) The samplesheet names both:

```csv
sample,mzml,condition,ms1_mzml
run4448,/data/4448.mzML,A,/data/4448.ms1im.mzML
```

biosaur2 runs single-process, because its exact fast path only applies with
`-nprocs 1`; it also needs numpy < 2 and falls back to the slow original code
otherwise. The container in `containers/biosaur2` checks both at build time.
Extra biosaur2 arguments go in `--biosaur2_args`.

biosaur2 needs about 10 GB of memory per GB of `.ms1im.mzML`, so a two-hour
run (7 GB) does not fit in one piece. `--biosaur2_chunk_minutes 20` processes
each run in 20-minute retention-time chunks with 2 minutes of overlap on each
side, and keeps every feature from the chunk whose core holds its apex. On a
PXD039875 run, 4-minute chunks gave the same features as one piece (526,276
against 526,215) and the same precursor coverage.
`--biosaur2_chunk_workers 3` runs three chunks of a run at once, with three
times the memory; the features are the same as with one. It shortens feature
detection when there are fewer runs than CPUs, and otherwise runs fewer
files side by side to the same end.

Even in chunks, biosaur2 reports about 1.8 million features per two-hour
timsTOF run, and Quandenser's feature matching then needs more than 32 GB
for six runs. `--biosaur2_min_scans 6` drops features whose monoisotopic
hill spans fewer than six MS1 scans. On a PXD028735 run that keeps 54% of
the features, and the share of MS2 precursors inside a feature falls only
from 63.0% to 62.1%.

Quandenser scores the candidate pairs of each matching step with Percolator
4.0, which reads them from a temporary file next to its results. On such
runs a step can have tens of millions of pairs. `--align_max_train 200000`
passes Percolator's `--subset-max-train`: it trains on at most that many
pairs and scores all of them with the trained weights. On two PXD039875
runs (2.3 million pairs in the second step), Percolator 4.0 took 45 s and
0.75 GB for that step with all pairs, against 12 minutes and 1.2 GB for the
Percolator 3.05 that Quandenser used before; training on 50,000 pairs took
21 s and no memory beyond what the run already held. On two PXD002370 runs,
training on 20,000 of 141,000–186,000 pairs kept 99.2–99.7% of the links.

Quandenser then builds the consensus spectra with MaRaCluster in its own
process. MaRaCluster reads the clustered MS2 spectra of up to 40 runs into
memory before it writes any, and with six two-hour timsTOF runs that took
more than 32 GB. `--consensus_files_per_batch 2` reads two runs at a time;
the consensus spectra do not change. Quandenser also frees its features and
links before this step, which on two PXD039875 runs lowered the memory at
its start from 1.6 to 0.6 GB.

biosaur2 reports each feature's ion mobility (1/K0). `--align_im_tol 0.03`
makes Quandenser require it to agree within that tolerance when matching
features between runs. `--precursor_im_tol 0.05` does the same when tying
MS2 spectra to their precursor features, using the 1/K0 that tdf2mzml writes
for each PASEF spectrum: without it, a spectrum's candidates are all features
in its isolation window whose retention-time span covers it, a median of 10
on PXD028735, a third of them singly charged.

`--instrument_precursor_rt_tol 0.5` adds the precursor the instrument
selected when no candidate has its charge and m/z. biosaur2's features on
timsTOF data span a median of 0.26 min, and on PXD028735 16% of the
identifiable spectra have a feature with their precursor's m/z and charge
whose span misses the spectrum. The option
adds the feature with the instrument's charge and m/z (within 20 ppm) that
lies closest in retention time, at most 0.5 min outside its span, or else
the instrument's precursor itself, which only places the spectrum in
clustering.

Both options apply to the clustering that makes consensus spectra and to
the links from features to those clusters. The retention-time alignment
keeps every feature whose span covers a spectrum: on PXD028735, applying the
options there as well removed two thirds of its retention-time pairs and
made it worse.

## What you get

```
results/
├── features/                          one <run>.features.tsv per input
├── quandenser/
│   ├── Quandenser.feature_groups.tsv  the quantification matrix
│   ├── consensus_spectra/             .ms2 files to search
│   ├── maracluster/                   MS2 clusters
│   └── dinosaur/                      features as Quandenser saw them
├── triqler/                           only with --run_identification
└── pipeline_info/
    ├── batch.tsv                      run order, i.e. the fileIdx mapping
    └── ...                            timeline, report, trace, DAG, versions
```

`Quandenser.feature_groups.tsv` has **no header**. It is a sequence of
blank-line-separated blocks, one per feature group, each line being

```
fileIdx  precMz  charge  rTime  intensity  spectrumId;linkPEP[,spectrumId;linkPEP...]
```

`fileIdx` is an integer index into the batch file, not a file name. The
pipeline sorts the batch file by run name, so index 0 is the alphabetically
first mzML, index 1 the second, and so on. The batch file itself is published
as `pipeline_info/batch.tsv`, which is the only record of that mapping — keep
it with the results.

## Identification and Triqler

Off by default, because it needs a protein database:

```bash
nextflow run statisticalbiotechnology/quandenser-again \
    -profile docker \
    --input samplesheet.csv \
    --fasta uniprot.fasta \
    --run_identification \
    --outdir results
```

This searches the consensus spectra with Crux Tide, rescores with Percolator,
maps the identifications back onto feature groups with Triqler's own converter,
and runs Triqler. Any other search engine works equally well — Quandenser is
agnostic about it — but you would need to add a module and keep the scan
numbering intact (see `docs/modularization.md`).

## Parameters

### Input/output

| Parameter | Default | Description |
|---|---|---|
| `--input` | — | Samplesheet CSV. Required. |
| `--outdir` | `results` | Output directory. |

### Quandenser

| Parameter | Default | Description |
|---|---|---|
| `--parallel_feature_detection` | `true` | Run Dinosaur as one task per file. Setting this false reverts to Quandenser's internal serial loop. |
| `--prefix` | `Quandenser` | Output file prefix. |
| `--seed` | `1` | Random seed for Dinosaur and Percolator. |
| `--max_missing` | `null` | Maximum missing values per quantification row. Unset means Quandenser's own default of `numFiles/4`, which makes the result depend on the batch size; set it for reproducibility across experiments. |
| `--maracluster_pvalue_cutoff` | `-10.0` | log(p) threshold for MS2 clustering. |
| `--align_mz_tol` | `20.0` | Mass tolerance for matching features between runs, ppm. |
| `--align_rtime_tol` | `10.0` | Retention-time tolerance, in standard deviations of the alignment. |
| `--biosaur2_chunk_minutes` | `null` | Run biosaur2 in retention-time chunks of this many minutes, which bounds its memory; needed for two-hour timsTOF runs. |
| `--biosaur2_chunk_workers` | `null` | Number of `--biosaur2_chunk_minutes` chunks to run at once, each with its own memory; the features do not change. |
| `--biosaur2_min_scans` | `null` | Drop biosaur2 features spanning fewer MS1 scans than this; 6 halves the feature count on two-hour timsTOF runs. |
| `--align_im_tol` | `null` | Ion-mobility (1/K0) tolerance for matching features between runs. Needs biosaur2 features from timsTOF data and a Quandenser built from this repository; unset ignores ion mobility. |
| `--precursor_im_tol` | `null` | Ion-mobility (1/K0) tolerance between an MS2 spectrum and the features taken as its precursor candidates. Needs timsTOF spectra, biosaur2 features and a Quandenser built from this repository; unset ignores ion mobility. |
| `--instrument_precursor_rt_tol` | `null` | When no precursor candidate of an MS2 spectrum has the charge and m/z of the instrument's precursor, add the feature that does and lies closest in retention time, at most this many minutes outside its span, or else the instrument's precursor itself. Needs a Quandenser built from this repository; unset adds neither. |
| `--align_max_train` | `null` | Train Percolator on at most this many candidate pairs per feature-matching step (its `--subset-max-train`) and score all pairs with the trained weights. Needs a Quandenser built from this repository; unset trains on all pairs. |
| `--consensus_files_per_batch` | `null` | Number of runs whose clustered MS2 spectra the consensus step holds in memory at once, at least 2; unset keeps MaRaCluster's 40. Needs a Quandenser built from this repository. |
| `--intensity_score_cut` | `0.5` | Intensity score ratio cut-off per cluster. |
| `--ft_link_cut` | `0.25` | PEP cut-off for matching features between runs. |
| `--percolator_train_fdr` / `--percolator_test_fdr` | `0.02` | FDR thresholds for the internal Percolator. Always passed together, because passing only one triggers an upstream option-parsing bug. |
| `--ft_link_candidates` | `null` | Candidates considered when matching features between runs. |
| `--target_search_threshold` | `null` | Minimum PEP for re-searching a feature with a targeted search. `1.0` skips the targeted search, the second most expensive stage in the tool. |
| `--quandenser_args` | `null` | Anything else, appended verbatim. |

The last two need a Quandenser built from this repository. In released 0.03.2
they assign to each other's variables (`src/Quandenser.cpp:289-295`), so
`--target-search-threshold` silently sets a candidate count and
`--ft-link-candidates` silently overwrites the feature-link PEP cut-off. Both
are accepted by an older binary rather than rejected, so the pipeline still
runs against one; it just will not skip the targeted search. See
`docs/modularization.md`.

### Identification and Triqler

| Parameter | Default | Description |
|---|---|---|
| `--run_identification` | `false` | Search the consensus spectra. |
| `--fasta` | `null` | Protein database. Required with the above. |
| `--enzyme` | `trypsin/p` | Digestion enzyme. |
| `--allowed_missed_cleavages` | `2` | |
| `--precursor_mass_tolerance` | `20.0` | With `--precursor_mass_tolerance_unit`, default `ppm`. |
| `--skip_triqler` | `false` | Stop after producing the Triqler input file. |
| `--fold_change_eval` | `0.8` | Triqler fold-change evaluation threshold, log2. |
| `--retain_unidentified` | `true` | Keep feature groups with no identification. |
| `--skip_normalization` | `false` | Skip retention-time normalisation. Necessary on small datasets: the normalisation averages over a fixed 2000-point window and fails on inputs yielding fewer feature groups than that. |

### Resources

| Parameter | Default | Description |
|---|---|---|
| `--max_cpus` | `16` | |
| `--max_memory` | `128.GB` | |
| `--max_time` | `240.h` | |

On a laptop, lower them:

```bash
nextflow run . -profile docker --input s.csv --max_cpus 4 --max_memory 12.GB
```

Requests are clamped to these ceilings, so a task asking for 48 GB on a 12 GB
machine gets 12 GB rather than never being scheduled.

Memory matters more than usual here. Dinosaur defaults to asking the JVM for a
24 GB heap, and no environment variable can change it — the `-Xmx` is compiled
into the command line Quandenser builds. The pipeline derives the heap from
what each task was actually granted, which is the only thing that works. If you
run the container by hand, pass `--dinosaur-memory` yourself.

## Resuming

```bash
nextflow run ... -resume
```

Note that Quandenser has its own informal resume mechanism: it skips work whose
output file already exists. That is convenient by hand and wrong under a
workflow engine, because it is keyed on existence rather than on content or
parameters — change a parameter and it will happily reuse intermediates
computed with the old one. Every task here gets a clean directory so that
Nextflow's content-addressed caching is the only caching in play. Do not point
the pipeline at a pre-existing Quandenser output folder.

## Containers

There is no Quandenser package on bioconda or biocontainers, so the image is
built from this repository:

```bash
git submodule update --init --recursive
docker build -t quandenser:0.03.2 -f containers/quandenser/Dockerfile .
nextflow run . -profile docker --input s.csv --quandenser_container quandenser:0.03.2
```

Expect the build to take the better part of an hour, most of it compiling Boost
and ProteoWizard. The other tools (Crux, Triqler) come from existing
biocontainers.

The ProteoWizard source is pinned by build id and checksum in
`containers/quandenser/pin-proteowizard.sh`, so the same Dockerfile produces
the same dependencies tomorrow. Upstream's build script instead fetches
whatever ProteoWizard's CI built most recently, which is why this project's
from-source build stopped working without anyone changing it. To move to a
newer ProteoWizard, change `PWIZ_BUILD_ID`, `PWIZ_VERSION` and `PWIZ_SHA256`
in the Dockerfile together and expect to revisit the Boost repair alongside
them.
