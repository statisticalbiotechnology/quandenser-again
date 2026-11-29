"""Rebuild Quandenser's retention-time pairs (MaRaClusterIO::generateRTimePairs)
for one run pair from a spectrum_to_precursor_map.dat and the cluster file,
and measure their spread around a smooth fit, split by whether a feature's
span covers its spectrum (features added by --instrument-precursor-rt-tol
need not). map.dat is <work>/maracluster/Quandenser.spectrum_to_precursor_map.dat,
raw records of ScanId (2 x uint32) and DinosaurFeature (36 bytes); the
cluster file names runs by mzML file name; rt_<run>.tsv holds MS2 index and
scan start time (min), e.g. from
  awk 'match($0, /<spectrum index="[0-9]+"/) { i = substr($0, RSTART+17, RLENGTH-18); ms2 = 0 }
       /"ms level" value="2"/ { ms2 = 1 }
       ms2 && /"scan start time"/ { match($0, /value="[0-9.eE+-]+"/); print i "\t" substr($0, RSTART+7, RLENGTH-8); ms2 = 0 }' run.mzML

    pasef_rtpairs.py <map.dat> <clusters.tsv> <i> <run_i.mzML> <rt_i.tsv> <j> <run_j.mzML> <rt_j.tsv>
"""
import sys
import numpy as np
import pandas as pd
mp, cl_fn, i, ni, rti, j, nj, rtj = sys.argv[1:9]
i, j = int(i), int(j)
dt = np.dtype([('sf', '<u4'), ('scan', '<u4'), ('mz', '<f4'), ('rt', '<f4'), ('inten', '<f4'),
               ('rs', '<f4'), ('re', '<f4'), ('z', '<i4'), ('ffile', '<i4'), ('fidx', '<i4'), ('im', '<f4')])
a = np.fromfile(mp, dtype=dt)
a = pd.DataFrame(a[(a['sf'] == i) | (a['sf'] == j)])
cl = pd.read_csv(cl_fn, sep='\t', header=None, names=['file', 'scan', 'cluster']).dropna()
cl = cl[cl.file.isin([ni, nj])]
cl['sf'] = np.where(cl.file == ni, i, j)
cl = cl[['sf', 'scan', 'cluster']].astype({'scan': 'uint32', 'cluster': 'int64', 'sf': 'uint32'})
srt = pd.concat([pd.read_csv(f, sep='\t', header=None, names=['scan', 'srt']).assign(sf=k)
                 for f, k in [(rti, i), (rtj, j)]]).astype({'scan': 'uint32', 'sf': 'uint32'})
a = a.merge(cl, on=['sf', 'scan']).merge(srt, on=['sf', 'scan'])
srt32 = a.srt.astype(np.float32)  # Quandenser compares in single precision
a['fb'] = ~((a.rs <= srt32) & (a.re >= srt32))
print(f'links in runs {i},{j}: {len(a)}; span misses spectrum (fallback): {100 * a.fb.mean():.1f}%')
x, y = a[a.sf == i], a[a.sf == j]
p = x[['cluster', 'z', 'mz', 'rt', 'fb']].merge(y[['cluster', 'z', 'mz', 'rt', 'fb']], on=['cluster', 'z'], suffixes=('_i', '_j'))
p = p[np.abs(p.mz_j - p.mz_i) <= 20e-6 * p.mz_i]
p['d'] = p.rt_j - p.rt_i
# smooth: median of d in 1-min bins of rt_i, interpolated
b = np.floor(p.rt_i)
med = p.groupby(b).d.median()
p['res'] = p.d - np.interp(p.rt_i, med.index + 0.5, med.values)
rs = lambda r: 1.4826 * np.median(np.abs(r)) if len(r) else np.nan
fb = p.fb_i | p.fb_j
print(f'pairs {len(p)}: robust sd {rs(p.res):.3f} min; without fallback features {(~fb).sum()} pairs, '
      f'{rs(p.res[~fb]):.3f}; with one {fb.sum()} pairs, {rs(p.res[fb]):.3f}')
for q in [.5, .9, .99]:
    print(f'  |residual| q{int(q*100)}: all {np.quantile(np.abs(p.res), q):.2f}  no-fallback {np.quantile(np.abs(p.res[~fb]), q):.2f}  fallback {np.quantile(np.abs(p.res[fb]), q) if fb.any() else float("nan"):.2f}')
