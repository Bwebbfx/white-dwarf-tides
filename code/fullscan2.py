"""Full-Coriolis scans with the full-Coriolis region extended to r_m=0.97, friction only in r<r_fric."""
import sys, time, pickle; sys.path.insert(0, '.')
import numpy as np
from tides import Model
from corehyb import solve_hybrid
path = sys.argv[1]; tag = sys.argv[2]
cases = [tuple(float(v) if i < 1 else int(v) for i, v in enumerate(c.split(':'))) for c in sys.argv[3].split(',')]
nom = int(sys.argv[4]); gfac = float(sys.argv[5]); L = int(sys.argv[6]); r_m = float(sys.argv[7]); r_f = float(sys.argv[8])
dotar = len(sys.argv) > 9 and sys.argv[9] == 'tar'
M = Model(path)
res = {}
gm = lambda a: np.exp(np.nanmean(np.log(np.abs(a[np.abs(a) > 0])))) if np.any(np.abs(a) > 0) else np.nan
for q, m in cases:
    lo, hi = (0.004, 0.05) if (m < 0 and q >= 6) else (0.01, 0.05)
    om = np.logspace(np.log10(lo), np.log10(hi), nom)
    Fo = np.full(nom, np.nan); Dc = np.full(nom, np.nan); Ft = np.full(nom, np.nan)
    t = time.time()
    for i, o in enumerate(om):
        try:
            H = solve_hybrid(M, o, q, m, L=L, mode='full', gamma=gfac * o, r_m=r_m, r_fric=r_f)
            Fo[i] = H['Fout']; Dc[i] = H['Dcore']
        except Exception as e:
            print('fail', q, m, o, e, flush=True)
        if dotar:
            try: Ft[i] = solve_hybrid(M, o, q, m, L=L, mode='tar')['F']
            except Exception: pass
    res[(q, m)] = dict(om=om, Fout=Fo, Dcore=Dc, Ftar=Ft)
    print('q=%5.2f m=%+d  gm|F_full|=%.3e mean|F_full|=%.3e  %s Dcore/Fout med=%.2f (%.0fs)' % (
        q, m, gm(Fo), np.nanmean(np.abs(Fo)), ('gm|F_tar|=%.3e' % gm(Ft)) if dotar else '', np.nanmedian(np.abs(Dc / Fo)), time.time() - t), flush=True)
    pickle.dump(res, open('../out/fullscan2_%s.pkl' % tag, 'wb'))
