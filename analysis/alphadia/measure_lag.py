"""Median lag (min) of a diaPASEF run behind the DDA run of the same sample,
over the precursors alphaDIA identified in a slice of it whose DIA RT lies in
[lo, hi] minutes of the run. Prints the lag alone, for run_slices.sh.

    measure_lag.py <alphadia output dir> <slice.d> <lo_min> <hi_min> <dda_run_idx>
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dda_rt import FEATURE_GROUPS, PSMS, dda_rt  # noqa: E402

search, d, lo, hi, run = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
dia = pd.read_parquet(os.path.join(search, 'precursors.parquet'))
off = float(open(os.path.join(d, 'rt_offset_s.txt')).read())
dia['rt_run'] = (dia['precursor.rt.observed'] + off) / 60
dia = dia[(dia['rt_run'] >= lo) & (dia['rt_run'] <= hi)]
obs = dda_rt(PSMS, FEATURE_GROUPS, run)
key = pd.MultiIndex.from_arrays([dia['precursor.sequence'], dia['precursor.charge'].astype(int)])
lag = dia['rt_run'].values - obs.reindex(key).values
lag = lag[~np.isnan(lag)]
if len(lag) < 50:
    sys.exit(f'only {len(lag)} shared precursors at {lo}-{hi} min')
print(f'{np.median(lag):.2f}')
print(f'{len(lag)} shared precursors at {lo}-{hi} min, lag IQR '
      f'[{np.quantile(lag, 0.25):.2f}, {np.quantile(lag, 0.75):.2f}]', file=sys.stderr)
