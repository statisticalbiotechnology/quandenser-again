#!/bin/bash
# Search one set of Quandenser consensus spectra with Crux Tide and rescore
# with Percolator, the settings every comparison here uses: concatenated
# target-decoy, 20 ppm precursor window, 0.02 Th fragment bins.
#
#   search.sh <results_dir> <out_dir> [tide_index]
#
# The default index is UPS1 + reviewed yeast, built once under
# PXD002370/search; pass another for other datasets.
#
# Tide 4.1 does not release memory while it searches: on a file of 200,000
# PASEF consensus spectra (PXD028735) it passed 16 GB. Each consensus file is
# therefore cut into chunks of SEARCH_CHUNK spectra (default 50000), each
# searched in a call of its own, and the outputs are concatenated with the
# file column set back to the consensus file (scan numbers are unique across
# Quandenser's consensus files). SEARCH_MEMORY sets the container limit
# (default 24g).
set -euo pipefail
RES=$(readlink -f "$1"); OUT=$(readlink -f -m "$2")
P=/home/lukask/data/PXD002370
INDEX=$(readlink -f "${3:-$P/search/tide_index}"); IDIR=$(dirname "$INDEX")
IMG=quay.io/biocontainers/crux-toolkit:4.1--h503566f_3
MEM=${SEARCH_MEMORY:-24g}
CHUNK=${SEARCH_CHUNK:-50000}
mkdir -p "$OUT/tide/chunks"
: > "$OUT/tide.log"
first=1
for MS2 in "$RES"/quandenser/consensus_spectra/*.ms2; do
  BASE=$(basename "$MS2" .ms2)
  rm -f "$OUT/tide/chunks/$BASE".c*.ms2
  # chunks break at S lines; each repeats the file's H header lines
  awk -v n=$CHUNK -v pre="$OUT/tide/chunks/$BASE" '
    /^H/ && !k { hdr = hdr $0 "\n"; next }
    /^S/ { if (k % n == 0) { if (f) close(f); f = sprintf("%s.c%03d.ms2", pre, k / n + 1); printf "%s", hdr > f } k++ }
    f { print > f }' "$MS2"
  for C in "$OUT/tide/chunks/$BASE".c*.ms2; do
    PART="$OUT/tide/$(basename "$C" .ms2)"
    docker run --rm --memory $MEM -v "$IDIR":"$IDIR":ro -v "$OUT":"$OUT" -w "$OUT" $IMG \
        crux tide-search --overwrite T --concat T --num-threads 4 \
        --precursor-window 20 --precursor-window-type ppm --mz-bin-width 0.02 --mz-bin-offset 0.0 \
        --output-dir "$PART" "$C" "$INDEX" >> "$OUT/tide.log" 2>&1
    awk -F'\t' -v OFS='\t' -v f="$MS2" -v first=$first 'NR == 1 { if (first) print; next } { $1 = f; print }' "$PART/tide-search.txt"
    first=0
    rm "$PART/tide-search.txt" "$C"
  done
done > "$OUT/tide/tide-search.txt"
docker run --rm --memory $MEM -v "$OUT":"$OUT" -w "$OUT" $IMG \
    crux percolator --overwrite T --output-dir "$OUT/percolator" "$OUT/tide/tide-search.txt" > "$OUT/percolator.log" 2>&1
awk -F'\t' 'NR>1 && $8<=0.01 {n++} END {print n " PSMs at 1% FDR"}' "$OUT/percolator/percolator.target.psms.txt"
