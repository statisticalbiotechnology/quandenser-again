"""Cut a predicted alphaDIA library down to the precursors expected to elute in
a retention-time slice of a run, with library RTs that alphaDIA maps onto the
slice's own time axis.

alphaDIA rescales the library RT column linearly so that its minimum and
maximum fall on the first and last RT of the data (_norm_to_rt in
workflow/peptidecentric/library_init.py). A slice of 15 of a gradient's 145
minutes, searched with the whole-gradient library, then has library RTs for
ten times its length, and ~90% of the precursors are absent. Here the
library's normalised RT predictions are mapped to minutes of the run with
peptides identified in the DDA run of the same sample (dda_rt.py),
precursors predicted within [start - margin, end + margin] are kept, and
their RT is set to the predicted time relative to the slice. That
is not clipped to the slice: alphaDIA maps the kept range linearly onto the
slice, which its calibration undoes, while clipping piles precursors up at
the slice ends.

With --rt-pred, the RTs predicted by an RT model fine-tuned on the DDA run
(tune_rt.py; minutes of the DDA run) are used instead of the binned map.
--shift adds the DIA run's lag behind the DDA run (minutes) to all of them.

    slice_library.py <speclib.hdf> <psms.txt> <feature_groups.tsv> <run_idx>
                     <start_min> <end_min> <margin_min> <out.hdf>
                     [--rt-pred rt.parquet] [--shift min]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from alphabase.spectral_library.base import SpecLibBase

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dda_rt import dda_rt  # noqa: E402

ap = argparse.ArgumentParser()
for a in ('lib_path', 'psm_path', 'fg_path'):
    ap.add_argument(a)
ap.add_argument('run', type=int)
for a in ('start', 'end', 'margin'):
    ap.add_argument(a, type=float)
ap.add_argument('out')
ap.add_argument('--rt-pred')
ap.add_argument('--shift', type=float, default=0.0)
o = ap.parse_args()
lib_path, psm_path, fg_path, run = o.lib_path, o.psm_path, o.fg_path, o.run
start, end, margin, out = o.start, o.end, o.margin, o.out

obs = dda_rt(psm_path, fg_path, run)

lib = SpecLibBase()
lib.load_hdf(lib_path, load_mod_seq=True)
pre = lib.precursor_df
key = pd.MultiIndex.from_arrays([pre['sequence'], pre['charge'].astype(int)])
rt_dda = obs.reindex(key).values
pairs = ~np.isnan(rt_dda)
x, y = pre['rt_norm_pred'].values[pairs], rt_dda[pairs]
print(f'{pairs.sum()} library precursors identified in DDA run {run}')

# monotone map: medians of observed RT in quantile bins of predicted RT
edges = np.unique(np.quantile(x, np.linspace(0, 1, 41)))
mid, med = [], []
for a, b in zip(edges[:-1], edges[1:]):
    s = (x >= a) & (x <= b)
    if s.sum() >= 20:
        mid.append(np.median(x[s]))
        med.append(np.median(y[s]))
med = np.maximum.accumulate(np.array(med))
pred = np.interp(pre['rt_norm_pred'].values, mid, med)
if o.rt_pred:
    tuned = pd.read_parquet(o.rt_pred).set_index('precursor_idx')['rt_dda_pred']
    pred = tuned.reindex(pre['precursor_idx'].values).values
    assert not np.isnan(pred).any()
res = y - pred[pairs]
q = np.quantile(res, [0.025, 0.25, 0.75, 0.975])
print(f'residuals on DDA identifications (min): 95% within [{q[0]:.1f}, {q[3]:.1f}], '
      f'IQR [{q[1]:.1f}, {q[2]:.1f}]')
inside = (y >= start) & (y <= end)
kept_obs = ((pred[pairs] >= start - margin) & (pred[pairs] <= end + margin))[inside].mean()
print(f'of DDA identifications at {start}-{end} min, {kept_obs:.1%} predicted within the margin')
# from here on, predicted minutes of the DIA run
pred = pred + o.shift

keep = (pred >= start - margin) & (pred <= end + margin)
print(f'keeping {keep.sum()} of {len(pre)} precursors ({keep.mean():.1%})')
lib._precursor_df = pre[keep].copy()
t = (pred[keep] - start) / (end - start)
lib._precursor_df['rt_pred'] = t
lib._precursor_df['rt_norm_pred'] = t
lib.remove_unused_fragments()
lib.save_hdf(out)
print(f'wrote {out}')
