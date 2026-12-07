"""Fine-tune alphaPeptDeep's RT model on the peptides identified in one DDA run
and predict the RT, in minutes of that run, of every precursor of a library.

Training data are the library precursors whose sequence and charge were
identified in the DDA run (dda_rt.py). A tenth of the sequences is held out
to report the error of the pretrained model (mapped to minutes by binned
medians, as slice_library.py did) and of the fine-tuned one.

    tune_rt.py <speclib.hdf> <psms.txt> <feature_groups.tsv> <run_idx> <out.parquet>
"""
import os
import sys

import numpy as np
import pandas as pd
from alphabase.spectral_library.base import SpecLibBase
from peptdeep.pretrained_models import ModelManager

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dda_rt import dda_rt  # noqa: E402

lib_path, psm_path, fg_path, run, out = sys.argv[1:6]
run = int(run)
SCALE = 150.0   # minutes per unit of rt_norm; covers the 145-min run

obs = dda_rt(psm_path, fg_path, run)

lib = SpecLibBase()
lib.load_hdf(lib_path, load_mod_seq=True)
pre = lib.precursor_df[['precursor_idx', 'sequence', 'mods', 'mod_sites', 'charge', 'nAA',
                        'rt_norm_pred']].copy()
del lib
key = pd.MultiIndex.from_arrays([pre['sequence'], pre['charge'].astype(int)])
pre['rt_dda'] = obs.reindex(key).values
ident = pre.dropna(subset=['rt_dda'])
seqs = ident['sequence'].unique()
rng = np.random.default_rng(1)
test_seqs = set(rng.choice(seqs, size=len(seqs) // 10, replace=False))
is_test = ident['sequence'].isin(test_seqs)
train, test = ident[~is_test].copy(), ident[is_test].copy()
print(f'{len(ident)} identified precursors, {len(train)} for training, {len(test)} held out')


def binned_map(x, y):
    edges = np.unique(np.quantile(x, np.linspace(0, 1, 41)))
    mid, med = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        s = (x >= a) & (x <= b)
        if s.sum() >= 20:
            mid.append(np.median(x[s]))
            med.append(np.median(y[s]))
    return np.array(mid), np.maximum.accumulate(np.array(med))


def report(name, res):
    q = np.quantile(res, [0.025, 0.25, 0.5, 0.75, 0.975])
    print(f'{name}: median {q[2]:+.2f} min, IQR [{q[1]:+.2f}, {q[3]:+.2f}], '
          f'95% [{q[0]:+.2f}, {q[4]:+.2f}], mean |err| {np.abs(res).mean():.2f} min')


mid, med = binned_map(train['rt_norm_pred'].values, train['rt_dda'].values)
report('pretrained, held out', test['rt_dda'].values - np.interp(test['rt_norm_pred'].values, mid, med))

mm = ModelManager(device='gpu')
mm.load_installed_models()
train['rt_norm'] = train['rt_dda'] / SCALE
tr = train.groupby(['sequence', 'mods', 'mod_sites', 'nAA'])['rt_norm'].median().reset_index()
mm.rt_model.train(tr, batch_size=256, epoch=40, warmup_epoch=5, lr=1e-4, verbose=True)

test_pred = mm.rt_model.predict(test[['sequence', 'mods', 'mod_sites', 'nAA']].copy())
report('fine-tuned, held out', test['rt_dda'].values - test_pred['rt_pred'].values * SCALE)

pep = pre[['sequence', 'mods', 'mod_sites', 'nAA']].drop_duplicates().reset_index(drop=True)
pep = mm.rt_model.predict(pep, batch_size=1024)
pre = pre.merge(pep[['sequence', 'mods', 'mod_sites', 'rt_pred']], on=['sequence', 'mods', 'mod_sites'],
                how='left')
pre['rt_dda_pred'] = pre['rt_pred'] * SCALE
pre[['precursor_idx', 'rt_dda_pred']].to_parquet(out)
print(f'wrote {out}: {len(pre)} precursors')
