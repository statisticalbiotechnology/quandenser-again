"""Retention times of the precursors identified in one DDA run of the same
sample: Quandenser consensus spectra at Percolator q <= 0.01, each placed at
the RT of the run's feature linked to it with the lowest PEP; median over the
spectra of a precursor. Modifications in brackets are stripped, as the alphaDIA
library has none but the fixed carbamidomethyl-C."""
import numpy as np
import pandas as pd

PSMS = ('/home/lukask/data/PXD028735/bench/pxd028735_p4d_im03_prec/percolator/'
        'percolator.target.psms.txt')
FEATURE_GROUPS = ('/home/lukask/git/quandenser-again/results/pxd028735_p4d_im03_prec/'
                  'quandenser/Quandenser.feature_groups.tsv')


def dda_rt(psm_path, fg_path, run):
    """Series of RT (min) indexed by (sequence, charge)."""
    psm = pd.read_csv(psm_path, sep='\t', usecols=['scan', 'charge', 'percolator q-value', 'sequence'])
    psm = psm[psm['percolator q-value'] <= 0.01].copy()
    psm['sequence'] = psm['sequence'].str.replace(r'\[[^\]]*\]', '', regex=True)
    best = {}
    with open(fg_path) as f:
        for line in f:
            c = line.rstrip('\n').split('\t')
            if len(c) < 6 or int(c[0]) != run:
                continue
            rt = float(c[3])
            for link in c[5].split(','):
                scan, pep = link.split(';')
                scan, pep = int(scan), float(pep)
                if scan not in best or pep < best[scan][0]:
                    best[scan] = (pep, rt)
    psm['rt_dda'] = psm['scan'].map(lambda s: best.get(s, (None, np.nan))[1])
    return psm.dropna(subset=['rt_dda']).groupby(['sequence', 'charge'])['rt_dda'].median()
