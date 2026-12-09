"""First encoder sketch on diaPASEF patches: for every ion row of a precursor's
patch, predict whether the ion is a fragment of that precursor.

Each ion is seen as four IM x RT maps (49 scans x 17 cycles): its own profile
and the profiles of the precursor's first three MS1 isotopes, each scaled to
its maximum, plus scalars (the ion's summed intensity and, unless --no-mz, its
m/z and m/z relative to the precursor). A small CNN turns them into a token per
ion, and a transformer over the ions of a patch gives each ion a logit, so the
model can use the other ions of the window as context.

Training labels (patch_labels.py): category 1, the fragments alphaDIA scored,
against category 0, the ions explained by no ion of the peptide. Categories 2
(other b/y ions) and 3 (a ions, losses, precursor) are left out of training
and used to test whether the model finds fragments alphaDIA did not use.
Precursors are split by peptide sequence, 80/10/10. Several label dirs (for
example one per retention-time slice) are pooled; test scores are also given
per dir.

Baselines: correlation of the ion's RT and IM profiles with those of the
monoisotopic MS1 peak, and a gradient-boosted classifier on m/z features
alone.

    train_membership.py <label dir>... <out_dir> [--no-mz] [--epochs 15]
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd
import torch
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import average_precision_score, roc_auc_score
from torch import nn


def parse():
    ap = argparse.ArgumentParser()
    ap.add_argument('data', nargs='+')
    ap.add_argument('out')
    ap.add_argument('--no-mz', action='store_true')
    ap.add_argument('--epochs', type=int, default=15)
    ap.add_argument('--batch', type=int, default=32)
    ap.add_argument('--lr', type=float, default=1e-3)
    return ap.parse_args()


class Data:
    def __init__(self, dirs):
        self.patches = [np.load(os.path.join(d, 'patches.npy'), mmap_mode='r') for d in dirs]
        self.start = np.cumsum([0] + [len(p) for p in self.patches])
        self.ms1 = np.concatenate([np.load(os.path.join(d, 'ms1.npy')) for d in dirs])
        self.lab = np.concatenate([np.load(os.path.join(d, 'labels.npy')) for d in dirs])
        self.mz = np.concatenate([np.load(os.path.join(d, 'ion_mz.npy')) for d in dirs])
        meta = []
        for d in dirs:
            m = pd.read_parquet(os.path.join(d, 'meta.parquet'))
            m['source'] = os.path.basename(os.path.normpath(d)).removesuffix('.train')
            meta.append(m)
        self.meta = pd.concat(meta, ignore_index=True)
        assert len(self.meta) == len(self.lab) == len(self.ms1) == self.start[-1]
        col = 'mz_calibrated' if 'mz_calibrated' in self.meta.columns else 'mz_library'
        self.pmz = self.meta[col].values.astype(np.float32)
        self.charge = self.meta['charge'].values.astype(np.int64)

    def split(self, seed=1):
        seqs = self.meta['sequence'].unique()
        rng = np.random.default_rng(seed)
        rng.shuffle(seqs)
        n = len(seqs)
        part = {s: 0 for s in seqs[:int(0.8 * n)]}
        part.update({s: 1 for s in seqs[int(0.8 * n):int(0.9 * n)]})
        part.update({s: 2 for s in seqs[int(0.9 * n):]})
        p = self.meta['sequence'].map(part).values
        return [np.flatnonzero(p == k) for k in range(3)]

    def rows(self, idx):
        """Patches of the sorted indices idx, from the dirs' memory maps."""
        f = np.searchsorted(self.start, idx, side='right') - 1
        return np.concatenate([np.asarray(self.patches[k][idx[f == k] - self.start[k]]) for k in np.unique(f)])

    def batch(self, idx, device):
        idx = np.sort(idx)
        x = torch.from_numpy(self.rows(idx)).to(device).float()                  # (b, ions, S, R)
        m = torch.from_numpy(self.ms1[idx]).to(device).float()                    # (b, 3, S, R)
        mz = torch.from_numpy(self.mz[idx]).to(device)
        pmz = torch.from_numpy(self.pmz[idx]).to(device)
        ch = torch.from_numpy(self.charge[idx]).to(device)
        lab = torch.from_numpy(self.lab[idx].astype(np.int64)).to(device)
        return x, m, mz, pmz, ch, lab


def shape(x):
    """Scale each map to its maximum (log1p intensities)."""
    return x / x.amax((-2, -1), keepdim=True).clamp_min(1e-3)


class Net(nn.Module):
    def __init__(self, use_mz, d=128):
        super().__init__()
        self.use_mz = use_mz
        self.cnn = nn.Sequential(
            nn.Conv2d(4, 32, 3, padding=1), nn.GELU(),
            nn.Conv2d(32, 32, 3, padding=1), nn.GELU(), nn.MaxPool2d(2),
            nn.Conv2d(32, 64, 3, padding=1), nn.GELU(), nn.MaxPool2d(2),
            nn.Conv2d(64, 64, 3, padding=1), nn.GELU(), nn.AdaptiveAvgPool2d(1), nn.Flatten())
        n_scalar = 2 + 3 + (2 if use_mz else 0)
        self.scalar = nn.Sequential(nn.Linear(n_scalar, 64), nn.GELU())
        self.proj = nn.Linear(128, d)
        layer = nn.TransformerEncoderLayer(d, 4, 256, dropout=0.1, batch_first=True)
        self.context = nn.TransformerEncoder(layer, 2)
        self.head = nn.Linear(d, 1)

    def forward(self, x, m, mz, pmz, ch, lab):
        b, n, S, R = x.shape
        img = torch.cat([shape(x).unsqueeze(2), shape(m).unsqueeze(1).expand(b, n, 3, S, R)], 2)
        tok = self.cnn(img.reshape(b * n, 4, S, R)).reshape(b, n, -1)
        tot = torch.log1p(torch.expm1(x).sum((-2, -1))) / 15
        sc = [tot, x.amax((-2, -1)) / 15, nn.functional.one_hot(ch - 2, 3).float().unsqueeze(1).expand(b, n, 3)]
        sc = [sc[0].unsqueeze(-1), sc[1].unsqueeze(-1), sc[2]]
        if self.use_mz:
            sc += [(mz / 1000).unsqueeze(-1), (mz / pmz[:, None]).unsqueeze(-1)]
        h = self.proj(torch.cat([tok, self.scalar(torch.cat(sc, -1))], -1))
        h = self.context(h, src_key_padding_mask=lab < 0)
        return self.head(h).squeeze(-1)


def predict(net, data, idx, device, bs=64):
    net.eval()
    out = np.zeros(data.lab[idx].shape, np.float32)
    with torch.no_grad():
        for k in range(0, len(idx), bs):
            sl = np.sort(idx[k:k + bs])
            out[k:k + len(sl)] = torch.sigmoid(net(*data.batch(sl, device))).cpu().numpy()
    return out


def scores(lab, p):
    """AUC and AP of each category against category 0."""
    r = {}
    for c in (1, 2, 3):
        s = (lab == 0) | (lab == c)
        y = (lab[s] == c).astype(int)
        r[f'cat{c}_auc'] = round(float(roc_auc_score(y, p[s])), 4)
        r[f'cat{c}_ap'] = round(float(average_precision_score(y, p[s])), 4)
    return r


def ms1_correlation(data, idx, S=24, R=8):
    """Product of the Pearson correlations of each ion's RT profile (summed over
    +-8 scans) and IM profile (summed over +-3 cycles) with those of the
    monoisotopic MS1 peak, negative IM correlations set to 0: the best of the
    profile-correlation scores tried (full map, central map, raw or log)."""
    def corr(a, b):
        a = a - a.mean(-1, keepdims=True)
        b = b - b.mean(-1, keepdims=True)
        den = np.sqrt((a * a).sum(-1) * (b * b).sum(-1))
        return np.where(den > 0, (a * b).sum(-1) / np.maximum(den, 1e-9), 0)
    out = np.zeros(data.lab[idx].shape, np.float32)
    for k in range(0, len(idx), 256):
        sl = np.sort(idx[k:k + 256])
        x = np.expm1(data.rows(sl).astype(np.float32))
        m = np.expm1(data.ms1[sl, :1].astype(np.float32))
        rt = corr(x[:, :, S - 8:S + 9].sum(2), m[:, :, S - 8:S + 9].sum(2))
        im = corr(x[:, :, :, R - 3:R + 4].sum(3), m[:, :, :, R - 3:R + 4].sum(3))
        out[k:k + len(sl)] = rt * np.clip(im, 0, None)
    return out


def mz_baseline(data, tr, te):
    def feats(idx):
        mz = data.mz[idx]
        return np.stack([mz, mz / data.pmz[idx, None],
                         np.broadcast_to(data.charge[idx, None], mz.shape)], -1).reshape(-1, 3)
    ytr = data.lab[tr].reshape(-1)
    s = (ytr == 0) | (ytr == 1)
    clf = HistGradientBoostingClassifier(max_iter=200).fit(feats(tr)[s], ytr[s])
    return clf.predict_proba(feats(te))[:, 1].reshape(data.lab[te].shape)


def main():
    o = parse()
    os.makedirs(o.out, exist_ok=True)
    torch.manual_seed(1)
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    data = Data(o.data)
    tr, va, te = data.split()
    print(f'precursors: {len(tr)} train, {len(va)} validation, {len(te)} test', flush=True)

    net = Net(not o.no_mz).to(device)
    opt = torch.optim.AdamW(net.parameters(), lr=o.lr, weight_decay=1e-4)
    steps = o.epochs * ((len(tr) + o.batch - 1) // o.batch)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, o.lr, total_steps=steps)
    rng = np.random.default_rng(1)
    best, log = -1, []
    for ep in range(o.epochs):
        net.train()
        t0, tot, n = time.time(), 0.0, 0
        for k, b in enumerate(np.array_split(rng.permutation(tr), len(tr) // o.batch)):
            x, m, mz, pmz, ch, lab = data.batch(b, device)
            logit = net(x, m, mz, pmz, ch, lab)
            use = (lab == 0) | (lab == 1)
            loss = nn.functional.binary_cross_entropy_with_logits(logit[use], (lab[use] == 1).float())
            opt.zero_grad()
            loss.backward()
            opt.step()
            sched.step()
            tot, n = tot + loss.item(), n + 1
        pv = predict(net, data, va, device)
        sv = scores(data.lab[va], pv)
        log.append(dict(epoch=ep + 1, loss=round(tot / n, 4), seconds=round(time.time() - t0), **sv))
        print(json.dumps(log[-1]), flush=True)
        if sv['cat1_auc'] > best:
            best = sv['cat1_auc']
            torch.save(net.state_dict(), os.path.join(o.out, 'model.pt'))

    net.load_state_dict(torch.load(os.path.join(o.out, 'model.pt')))
    pt = predict(net, data, te, device)
    lt = data.lab[te]
    pc = ms1_correlation(data, te)
    res = {'model': scores(lt, pt), 'ms1_correlation': scores(lt, pc),
           'mz_only': scores(lt, mz_baseline(data, tr, te))}
    src = data.meta['source'].values[te]
    if len(set(src)) > 1:
        res['by_source'] = {s: {'precursors': int((src == s).sum()), 'model': scores(lt[src == s], pt[src == s]),
                                'ms1_correlation': scores(lt[src == s], pc[src == s])}
                            for s in pd.unique(src)}
    # pseudo-spectra at p > 0.5: ions kept per precursor and what explains them
    keep = (pt > 0.5) & (lt >= 0)
    res['kept_per_precursor'] = round(float(keep.sum(1).mean()), 2)
    res['kept_by_category'] = {c: int((keep & (lt == c)).sum()) for c in (0, 1, 2, 3)}
    res['recall_by_category'] = {c: round(float((keep & (lt == c)).sum() / max((lt == c).sum(), 1)), 3)
                                 for c in (0, 1, 2, 3)}
    print(json.dumps(res, indent=1))
    json.dump(dict(args=vars(o), log=log, test=res), open(os.path.join(o.out, 'result.json'), 'w'), indent=1)
    meta = data.meta.iloc[te][['precursor_idx', 'sequence', 'charge', 'source']].reset_index(drop=True)
    np.savez_compressed(os.path.join(o.out, 'test_predictions.npz'), precursor_idx=meta['precursor_idx'].values,
                        source=meta['source'].values.astype(str), p=pt, label=lt, ion_mz=data.mz[te])


if __name__ == '__main__':
    main()
