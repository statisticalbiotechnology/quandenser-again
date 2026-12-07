"""Label the ion rows of a patch file from extract_patches.py by what explains
their m/z, and store the patches as log1p(intensity) in float16 .npy files
that train_membership.py memory-maps.

Row categories (labels.npy, int8):
  -1  empty row
   0  unexplained: not within tol ppm of any ion of the categories below
   1  a fragment alphaDIA scored for the precursor (frag.parquet; its top-12
      library fragments)
   2  another b or y ion of the peptide, charge 1 or 2, monoisotopic or +1
      isotope
   3  an a ion, a b or y ion minus H2O or NH3, or the precursor itself (first
      three isotopes)
Rows of category 0 still hold some fragments (internal ions, other losses),
and rows of categories 2 and 3 hold some chance matches; the rate of chance
matches is estimated with the theoretical ions shifted by -7 and +5 times
1.0005 m/z, which keeps them in the band of mass defects that peptide ions
occupy but matches no ion type above.

    patch_labels.py <patches.npz> <out_dir>
"""
import os
import sys

import numpy as np
import pandas as pd

PROTON = 1.007276
H2O = 18.010565
NH3 = 17.026549
CO = 27.994915
C13 = 1.003355
RESIDUE = dict(G=57.02146, A=71.03711, S=87.03203, P=97.05276, V=99.06841, T=101.04768,
               C=103.00919 + 57.02146, L=113.08406, I=113.08406, N=114.04293, D=115.02694,
               Q=128.05858, K=128.09496, E=129.04259, M=131.04049, H=137.05891, F=147.06841,
               R=156.10111, Y=163.06333, W=186.07931)


def theoretical(seq, prec_mz, z_prec):
    """m/z of b/y ions (charge 1-2, mono and +1 isotope) and of other
    explained ions (a ions, H2O/NH3 losses, precursor isotopes)."""
    m = np.array([RESIDUE[a] for a in seq])
    b = np.cumsum(m)[:-1]                       # b1..b(n-1) neutral residue sums
    y = np.cumsum(m[::-1])[:-1] + H2O           # y1..y(n-1)
    by = []
    other = []
    for z in (1, 2):
        for neutral in (b, y):
            mz = (neutral + z * PROTON) / z
            by += [mz, mz + C13 / z]
            other += [(neutral - H2O + z * PROTON) / z, (neutral - NH3 + z * PROTON) / z]
    other.append(b - CO + PROTON)
    other.append(prec_mz + np.arange(3) * C13 / z_prec)
    return np.concatenate(by), np.concatenate(other)


def near(x, ref, tol):
    """Whether each x lies within tol ppm of a value in ref."""
    ref = np.sort(ref)
    i = np.clip(np.searchsorted(ref, x), 1, len(ref) - 1)
    d = np.minimum(np.abs(x - ref[i - 1]), np.abs(x - ref[i]))
    return d <= x * tol * 1e-6


def main():
    src, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    z = np.load(src)
    meta = pd.read_parquet(os.path.splitext(src)[0] + '.meta.parquet')
    assert (meta['mods'].fillna('').str.replace('Carbamidomethyl@C', '').str.strip(';') == '').all()
    tol = float(z['tol_ppm'])
    mz, typ = z['ion_mz'], z['ion_type']
    mz_col = 'mz_calibrated' if 'mz_calibrated' in meta.columns else 'mz_library'
    lab = np.where(mz > 0, 0, -1).astype(np.int8)
    lab[typ >= 0] = 1
    chance = np.zeros(2)
    SHIFTS = (-7 * 1.0005, 5 * 1.0005)
    for i, (seq, pmz, zp) in enumerate(zip(meta['sequence'], meta[mz_col], meta['charge'])):
        by, other = theoretical(seq, pmz, int(zp))
        u = np.flatnonzero(lab[i] == 0)
        x = mz[i, u]
        lab[i, u[near(x, other, tol)]] = 3
        lab[i, u[near(x, by, tol)]] = 2
        for shift in SHIFTS:
            chance += near(x, by + shift, tol).sum(), near(x, other + shift, tol).sum()
    n_unl = ((lab == 0) | (lab >= 2)).sum()
    counts = {c: int((lab == c).sum()) for c in (0, 1, 2, 3)}
    print(f'rows per category {counts}; of {n_unl} rows not scored by alphaDIA, '
          f'{counts[2] / n_unl:.1%} b/y and {counts[3] / n_unl:.1%} other explained, '
          f'against {chance[0] / len(SHIFTS) / n_unl:.1%} and {chance[1] / len(SHIFTS) / n_unl:.1%} '
          f'with shifted ions')
    np.save(os.path.join(out, 'labels.npy'), lab)
    np.save(os.path.join(out, 'ion_mz.npy'), mz.astype(np.float32))
    np.save(os.path.join(out, 'ion_pred.npy'), z['ion_pred'])
    meta.to_parquet(os.path.join(out, 'meta.parquet'))
    for name in ('ms1', 'patches'):
        a = z[name]
        np.log1p(a, out=a)
        np.save(os.path.join(out, name + '.npy'), a.astype(np.float16))
        del a
    print(f'wrote {out}')


if __name__ == '__main__':
    main()
