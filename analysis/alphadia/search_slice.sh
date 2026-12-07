#!/bin/bash
# Search a retention-time slice of a diaPASEF run with alphaDIA 2.5.0, under a
# 16 GB memory cap. The slice is made by slice_d.py if it does not exist.
#   search_slice.sh <run> <start_min> <end_min> <library.hdf> <out_dir>
set -eu
D=/home/lukask/data/PXD028735/dia; E=/home/lukask/data/envs/alphadia-2.5.0
H=$(dirname "$(readlink -f "$0")")
run=$1; a=$2; b=$3; L=$4; O=$5; S=$D/slices/${run}_${a}-${b}.d
mkdir -p $D/slices
[ -d $S ] || python3 -I $H/slice_d.py $D/d/$run.d $S $a $b
systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 \
  /usr/bin/time -v $E/bin/alphadia --config $H/search.yaml \
  --library $L --file $S --output $O && rc=0 || rc=$?
echo "SEARCH_EXIT $rc"
