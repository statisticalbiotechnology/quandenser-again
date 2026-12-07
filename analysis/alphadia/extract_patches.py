"""Cut fragment x ion-mobility x retention-time patches around the precursors
alphaDIA identified in a diaPASEF run (or a slice made by slice_d.py), as
training data for spectrum encoders.

For each target precursor at the given q-value, the patch is a box around its
apex: +-R DIA cycles in retention time and +-S TIMS scans in ion mobility,
restricted to the pushes whose quadrupole window covers the precursor's m/z.
The box's detector events are summed over the central +-2 cycles and +-S/3
scans into a pseudo-MS2 spectrum, which is centroided greedily (most intense
TOF index first, claiming +-tol ppm). The patch holds the IM x RT profiles of

  * the fragments alphaDIA scored for the precursor (its top-k library
    fragments, at alphaDIA's calibrated m/z; rows 0..k-1), and
  * the most intense pseudo-spectrum centroids not within tol ppm of those,
    up to n_ions rows in all,

plus the MS1 profiles of the first three precursor isotopes. Every row carries
its m/z and, for library fragments, its ion type, number and charge, so a
model can be trained on the unannotated rows to tell fragments from
co-isolated ions.

    extract_patches.py <slice.d> <alphadia output dir> <out.npz>
        [--qval 0.01] [--cycles 8] [--scans 24] [--top-k 12] [--n-ions 64]
        [--tol-ppm 15]

Loads the whole slice uncompressed (about 6 bytes per detector event).
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
from alpharaw.bruker.timstof import TimsTOFBase

ISOTOPE = 1.0033548
FRAG_TYPES = ('b_z1', 'b_z2', 'y_z1', 'y_z2')


def parse():
    ap = argparse.ArgumentParser()
    ap.add_argument('d')
    ap.add_argument('search')
    ap.add_argument('out')
    ap.add_argument('--qval', type=float, default=0.01)
    ap.add_argument('--cycles', type=int, default=8)
    ap.add_argument('--scans', type=int, default=24)
    ap.add_argument('--top-k', type=int, default=12)
    ap.add_argument('--n-ions', type=int, default=64)
    ap.add_argument('--tol-ppm', type=float, default=15.0)
    ap.add_argument('--limit', type=int, default=0, help='first N precursors only (testing)')
    return ap.parse_args()


def load_psms(search, qval):
    """Target precursors at q <= qval. alphaDIA's psm.parquet has one row per
    precursor; its 'rank' is the rank of the chosen candidate, not a duplicate."""
    paths = glob.glob(os.path.join(search, 'quant', '*', 'psm.parquet'))
    if len(paths) != 1:
        sys.exit(f'expected one quant/*/psm.parquet in {search}, found {paths}')
    psm = pd.read_parquet(paths[0])
    assert psm['precursor_idx'].is_unique
    psm = psm[(psm['decoy'] == 0) & (psm['qval'] <= qval)]
    return psm.sort_values('precursor_idx').reset_index(drop=True)


def library_fragments(search, psm, top_k):
    """The fragments alphaDIA scored for each precursor (quant/*/frag.parquet,
    its top-k library fragments by predicted intensity), as arrays (n, top_k) of
    calibrated m/z, type index into FRAG_TYPES, ion number, predicted intensity
    and alphaDIA's profile correlation; m/z 0 where a precursor has fewer."""
    frag = pd.read_parquet(glob.glob(os.path.join(search, 'quant', '*', 'frag.parquet'))[0])
    frag = frag[frag['precursor_idx'].isin(psm['precursor_idx'])]
    frag = frag.sort_values(['precursor_idx', 'intensity_library'], ascending=[True, False])
    frag['k'] = frag.groupby('precursor_idx').cumcount()
    frag = frag[frag['k'] < top_k]
    row = np.searchsorted(psm['precursor_idx'].values, frag['precursor_idx'].values)
    col = frag['k'].values
    n = len(psm)
    out_mz = np.zeros((n, top_k), np.float32)
    out_type = np.full((n, top_k), -1, np.int8)
    out_num = np.zeros((n, top_k), np.int16)
    out_int = np.zeros((n, top_k), np.float32)
    out_cor = np.zeros((n, top_k), np.float32)
    assert set(frag['type'].unique()) <= {ord('b'), ord('y')} and (frag['loss_type'] == 0).all()
    out_mz[row, col] = frag['mz'].values
    out_type[row, col] = 2 * (frag['type'].values == ord('y')) + frag['charge'].values - 1
    out_num[row, col] = frag['number'].values
    out_int[row, col] = frag['intensity_library'].values
    out_cor[row, col] = frag['correlation'].values
    return out_mz, out_type, out_num, out_int, out_cor


class Raw:
    def __init__(self, d):
        t = TimsTOFBase(d)
        self.tof = t._tof_indices
        self.inten = t._intensity_values
        self.push_indptr = t._push_indptr
        self.mz_values = t._mz_values
        self.mobility = t._mobility_values
        self.rt = t._rt_values
        self.n_scans = t._scan_max_index
        cyc = t._cycle                              # (1, frames_per_cycle, scans, 2)
        assert cyc.shape[0] == 1
        self.cycle = cyc[0]
        self.fpc = self.cycle.shape[0]
        self.zeroth = int(t._zeroth_frame)
        self.n_cycles = (len(self.rt) - self.zeroth) // self.fpc
        ms1 = np.flatnonzero(self.cycle[:, 0, 0] == -1)
        assert len(ms1) == 1, 'expected one MS1 frame per cycle'
        self.ms1 = int(ms1[0])

    def events(self, pushes):
        """tof indices, intensities and push position of all events in pushes."""
        a = self.push_indptr[pushes]
        b = self.push_indptr[pushes + 1]
        n = b - a
        idx = np.repeat(a - np.cumsum(np.r_[0, n[:-1]]), n) + np.arange(n.sum())
        return self.tof[idx], self.inten[idx].astype(np.float32), np.repeat(np.arange(len(pushes)), n)


def box(raw, apex_cycle, apex_scan, R, S, quad_mz):
    """Pushes of the box as (frame, scan, cycle offset, scan offset); MS2 pushes
    only where the quadrupole window covers quad_mz, MS1 pushes separately."""
    cyc = np.arange(apex_cycle - R, apex_cycle + R + 1)
    scn = np.arange(apex_scan - S, apex_scan + S + 1)
    ok_c = (cyc >= 0) & (cyc < raw.n_cycles)
    ok_s = (scn >= 0) & (scn < raw.n_scans)
    lo, hi = raw.cycle[:, :, 0], raw.cycle[:, :, 1]   # (frames_per_cycle, scans)
    covers = (lo <= quad_mz) & (quad_mz <= hi)
    j, s = np.nonzero(covers[:, scn[ok_s]])
    s = scn[ok_s][s]
    ms2 = []
    for ci in np.flatnonzero(ok_c):
        f = raw.zeroth + cyc[ci] * raw.fpc + j
        ms2.append(np.stack([f, s, np.full_like(f, ci), s - (apex_scan - S)], 1))
    ms2 = np.concatenate(ms2) if ms2 else np.zeros((0, 4), np.int64)
    sv = scn[ok_s]
    ms1 = [np.stack([np.full_like(sv, raw.zeroth + cyc[ci] * raw.fpc + raw.ms1), sv,
                     np.full_like(sv, ci), sv - (apex_scan - S)], 1) for ci in np.flatnonzero(ok_c)]
    ms1 = np.concatenate(ms1) if ms1 else np.zeros((0, 4), np.int64)
    return ms2, ms1


def profiles(mz_ev, int_ev, pos, targets, tol, shape):
    """Sum events within tol ppm of each target m/z into (n_targets, scans, cycles)."""
    out = np.zeros((len(targets),) + shape, np.float32)
    if len(mz_ev) == 0:
        return out
    order = np.argsort(mz_ev)
    m = mz_ev[order]
    for k, t in enumerate(targets):
        if t <= 0:
            continue
        a, b = np.searchsorted(m, [t * (1 - tol * 1e-6), t * (1 + tol * 1e-6)])
        sel = order[a:b]
        np.add.at(out[k], (pos[sel, 1], pos[sel, 0]), int_ev[sel])
    return out


def centroids(mz_ev, int_ev, tol, n):
    """Greedy centroids of summed events: most intense m/z first, claiming tol ppm."""
    if len(mz_ev) == 0:
        return np.zeros(0), np.zeros(0)
    u, inv = np.unique(mz_ev, return_inverse=True)
    s = np.bincount(inv, int_ev)
    taken = np.zeros(len(u), bool)
    cm, ci = [], []
    for i in np.argsort(-s):
        if taken[i]:
            continue
        a, b = np.searchsorted(u, [u[i] * (1 - tol * 1e-6), u[i] * (1 + tol * 1e-6)])
        w = ~taken[a:b]
        tot = s[a:b][w].sum()
        cm.append((u[a:b][w] * s[a:b][w]).sum() / tot)
        ci.append(tot)
        taken[a:b] = True
        if len(cm) >= n:
            break
    return np.array(cm), np.array(ci)


def main():
    o = parse()
    psm = load_psms(o.search, o.qval)
    if o.limit:
        psm = psm.head(o.limit)
    print(f'{len(psm)} target precursors at q <= {o.qval}', flush=True)
    fmz, ftype, fnum, fint, fcor = library_fragments(o.search, psm, o.top_k)
    raw = Raw(o.d)
    print(f'loaded {o.d}: {len(raw.tof) / 1e9:.2f} G events, {raw.n_cycles} cycles of '
          f'{raw.fpc} frames, {raw.n_scans} scans', flush=True)

    R, S = o.cycles, o.scans
    shape = (2 * S + 1, 2 * R + 1)
    n = len(psm)
    patches = np.zeros((n, o.n_ions) + shape, np.float32)
    ms1 = np.zeros((n, 3) + shape, np.float32)
    ion_mz = np.zeros((n, o.n_ions), np.float32)
    ion_type = np.full((n, o.n_ions), -1, np.int8)   # -1: not a library fragment
    ion_num = np.zeros((n, o.n_ions), np.int16)
    ion_pred = np.zeros((n, o.n_ions), np.float32)
    ion_corr = np.zeros((n, o.n_ions), np.float32)   # alphaDIA's fragment correlation
    apex = np.zeros((n, 2), np.int32)

    mz_col = 'mz_calibrated' if 'mz_calibrated' in psm.columns else 'mz_library'
    # map frames of the precursor's window to cycles; apex = nearest frame in RT
    frame_cycle = (np.arange(len(raw.rt)) - raw.zeroth) // raw.fpc
    for i, p in enumerate(psm.itertuples(index=False)):
        pmz, z = getattr(p, mz_col), int(p.charge)
        apex_scan = int(np.argmin(np.abs(raw.mobility - p.mobility_observed)))
        apex_cycle = int(frame_cycle[np.argmin(np.abs(raw.rt - p.rt_observed))])
        apex[i] = apex_cycle, apex_scan
        ms2_push, ms1_push = box(raw, apex_cycle, apex_scan, R, S, pmz)
        tof, it, k = raw.events(ms2_push[:, 0] * raw.n_scans + ms2_push[:, 1])
        mz_ev = raw.mz_values[tof]
        pos = ms2_push[k][:, 2:4]

        core = (np.abs(pos[:, 0] - R) <= 2) & (np.abs(pos[:, 1] - S) <= S // 3)
        cm, _ = centroids(mz_ev[core], it[core], o.tol_ppm, o.n_ions)
        lib = fmz[i][fmz[i] > 0]
        if len(lib):
            near = np.abs(cm[:, None] - lib[None, :]) <= lib[None, :] * o.tol_ppm * 1e-6
            cm = cm[~near.any(1)]
        nk = int((fmz[i] > 0).sum())
        targets = np.r_[fmz[i][:nk], cm][:o.n_ions]
        patches[i, :len(targets)] = profiles(mz_ev, it, pos, targets, o.tol_ppm, shape)
        ion_mz[i, :len(targets)] = targets
        ion_type[i, :nk] = ftype[i, :nk]
        ion_num[i, :nk] = fnum[i, :nk]
        ion_pred[i, :nk] = fint[i, :nk]
        ion_corr[i, :nk] = fcor[i, :nk]

        tof1, it1, k1 = raw.events(ms1_push[:, 0] * raw.n_scans + ms1_push[:, 1])
        iso = pmz + np.arange(3) * ISOTOPE / z
        ms1[i] = profiles(raw.mz_values[tof1], it1, ms1_push[k1][:, 2:4], iso, o.tol_ppm, shape)
        if (i + 1) % 1000 == 0:
            print(f'{i + 1}/{n}', flush=True)

    meta = psm[[c for c in ('precursor_idx', 'sequence', 'mods', 'mod_sites', 'charge',
                            mz_col, 'rt_observed', 'mobility_observed', 'qval', 'proba',
                            'proteins', 'decoy') if c in psm.columns]].copy()
    offset = os.path.join(o.d, 'rt_offset_s.txt')
    meta['rt_run_s'] = meta['rt_observed'] + (float(open(offset).read()) if os.path.exists(offset) else 0.0)
    meta.to_parquet(os.path.splitext(o.out)[0] + '.meta.parquet')
    np.savez_compressed(
        o.out, patches=patches, ms1=ms1, ion_mz=ion_mz, ion_type=ion_type,
        ion_num=ion_num, ion_pred=ion_pred, ion_corr=ion_corr, apex=apex,
        mobility=raw.mobility.astype(np.float32),
        cycle_rt=raw.rt[raw.zeroth::raw.fpc].astype(np.float32),
        frag_types=np.array(FRAG_TYPES), tol_ppm=o.tol_ppm)
    print(f'wrote {o.out}: patches {patches.shape} (ions x scans x cycles), ms1 {ms1.shape}')


if __name__ == '__main__':
    main()
