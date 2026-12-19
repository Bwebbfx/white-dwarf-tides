"""Frequency-window scans: full-Coriolis core (+TAR envelope) vs TAR everywhere."""
import sys, time, pickle; sys.path.insert(0, '.')
import numpy as np
from tides import Model
from corehyb import solve_hybrid
path = sys.argv[1]; tag = sys.argv[2]
cases = [tuple(float(v) if i < 1 else int(v) for i, v in enumerate(c.split(':'))) for c in sys.argv[3].split(',')]
nom = int(sys.argv[4]) if len(sys.argv) > 4 else 40
gfac = float(sys.argv[5]) if len(sys.argv) > 5 else 0.003
L = int(sys.argv[6]) if len(sys.argv) > 6 else 24
M = Model(path)
res = {}
for q, m in cases:
    lo, hi = (0.004, 0.05) if (m < 0 and q >= 6) else (0.01, 0.05)
    om = np.logspace(np.log10(lo), np.log10(hi), nom)
    Ff = np.full(nom, np.nan); Ft = np.full(nom, np.nan); Fo = np.full(nom, np.nan); Dc = np.full(nom, np.nan)
    t = time.time()
    for i, o in enumerate(om):
        try:
            Hf = solve_hybrid(M, o, q, m, L=L, mode='full', gamma=gfac * o)
            Ff[i] = Hf['F']; Fo[i] = Hf['Fout']; Dc[i] = Hf['Dcore']
        except Exception as e:
            print('fail full', q, m, o, e, flush=True)
        try:
            Ht = solve_hybrid(M, o, q, m, L=L, mode='tar')
            Ft[i] = Ht['F']
        except Exception as e:
            print('fail tar', q, m, o, e, flush=True)
    res[(q, m)] = dict(om=om, Ffull=Ff, Fout=Fo, Dcore=Dc, Ftar=Ft)
    gm = lambda a: np.exp(np.nanmean(np.log(np.abs(a[np.abs(a) > 0])))) if np.any(np.abs(a) > 0) else np.nan
    print('q=%5.2f m=%+d  gm|F| full(out)=%.3e tar=%.3e ratio=%.2e | mean|F| full=%.3e tar=%.3e ratio=%.2e | Dcore/Fout med=%.2f  (%.0fs)' % (
        q, m, gm(Fo), gm(Ft), gm(Fo) / gm(Ft), np.nanmean(np.abs(Fo)), np.nanmean(np.abs(Ft)),
        np.nanmean(np.abs(Fo)) / np.nanmean(np.abs(Ft)), np.nanmedian(np.abs(Dc / Fo)), time.time() - t), flush=True)
    pickle.dump(res, open('../out/fullscan_%s.pkl' % tag, 'wb'))
