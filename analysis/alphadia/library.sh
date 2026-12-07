#!/bin/bash
# Predict the HYE spectral library with alphaDIA 2.5.0 (alphaPeptDeep on the GPU).
#   library.sh <out_dir>
D=/home/lukask/data/PXD028735/dia; E=/home/lukask/data/envs/alphadia-2.5.0
H=$(dirname "$(readlink -f "$0")")
/usr/bin/time -v $E/bin/alphadia --config $H/library.yaml \
  --fasta /home/lukask/data/PXD028735/db/hye.fasta --output "$1"
echo "LIBRARY_EXIT $?"
