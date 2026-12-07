#!/bin/bash
# Search a diaPASEF run slice by slice and cut encoder patches from each slice.
# Slices are done outward from one that is already searched: the library of
# each is cut with the DIA run's lag behind the DDA run measured in the nearest
# 5 min of its neighbour (measure_lag.py), as the lag drifts along the gradient
# (4.1 to 4.6 min within 85-100 min of A_Alpha_01). A slice whose search fails
# or that has too few identifications reuses its neighbour's lag.
#   run_slices.sh <run> <dda_run_idx> <library_dir> <plan>
# Plan lines: start end neighbour lag_lo lag_hi [fallback_lag]; neighbour is
# an output directory under alphadia/, its slice that name up to the first dot.
set -u
D=/home/lukask/data/PXD028735/dia; E=/home/lukask/data/envs/alphadia-2.5.0/bin/python
H=$(dirname "$(readlink -f "$0")")
run=$1; ddarun=$2; LIB=$3; plan=$4
PSMS=$($E -I -c "import sys; sys.path.insert(0, '$H'); import dda_rt; print(dda_rt.PSMS)")
FG=$($E -I -c "import sys; sys.path.insert(0, '$H'); import dda_rt; print(dda_rt.FEATURE_GROUPS)")
mkdir -p $D/patches
while read -u 3 a b nb lo hi fallback; do
  tag=${run}_${a}-${b}; O=$D/alphadia/$tag
  echo "=== $tag $(date '+%d %H:%M')"
  if [ -f $O/precursors.parquet ]; then echo "already searched"; else
    lag=$($E -I $H/measure_lag.py $D/alphadia/$nb $D/slices/${nb%%.*}.d $lo $hi $ddarun) \
      || lag=$(cat $D/alphadia/$nb.lag 2>/dev/null || echo "${fallback:-4.3}")
    echo "$lag" > $O.lag; echo "lag $lag min (from $nb, $lo-$hi min)"
    [ -d $D/slices/$tag.d ] || python3 -I $H/slice_d.py $D/d/$run.d $D/slices/$tag.d $a $b
    systemd-run --user --scope -q -p MemoryMax=14G -p MemorySwapMax=0 \
      $E -I $H/slice_library.py $LIB/speclib.hdf $PSMS $FG $ddarun $a $b 5 $LIB/speclib.$a-$b.hdf \
      --rt-pred $LIB/rt_tuned_$run.parquet --shift $lag > $O.slice_library.log 2>&1 \
      || { echo "SLICE_LIBRARY_FAILED"; tail -3 $O.slice_library.log; continue; }
    grep -E "keeping|predicted within" $O.slice_library.log
    $H/search_slice.sh $run $a $b $LIB/speclib.$a-$b.hdf $O > $D/alphadia/search_$tag.log 2>&1
    grep -E "SEARCH_EXIT|Elapsed \(wall|Maximum res" $D/alphadia/search_$tag.log
    [ -f $O/precursors.parquet ] || { echo "NO_RESULTS"; continue; }
    sed -n 2p $O/stat.tsv | cut -f3,4 | sed 's/^/precursors, proteins: /'
  fi
  P=$D/patches/$tag.npz
  [ -f $P ] && continue
  systemd-run --user --scope -q -p MemoryMax=12G -p MemorySwapMax=0 /usr/bin/time -v \
    $E -I $H/extract_patches.py $D/slices/$tag.d $O $P > $D/patches/extract_$tag.log 2>&1
  grep -E "^wrote|Elapsed \(wall|Maximum res" $D/patches/extract_$tag.log
done 3< <(grep -vE '^\s*(#|$)' "$plan")
echo RUN_SLICES_DONE
