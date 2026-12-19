import sys, time; sys.path.insert(0, '.')
import numpy as np
from tides import Model
from corehyb import solve_hybrid
M = Model(sys.argv[1]); q = float(sys.argv[2]); m = int(sys.argv[3]); lo, hi = float(sys.argv[4]), float(sys.argv[5])
om = np.logspace(np.log10(lo), np.log10(hi), 10)
gm = lambda a: np.exp(np.nanmean(np.log(np.abs(a[np.abs(a) > 0]))))
for lab, kw in [('base L24 g.003 rf.78 rm.97', dict(L=24, g=0.003, r_fric=0.78, r_m=0.97)),
                ('L32', dict(L=32, g=0.003, r_fric=0.78, r_m=0.97)),
                ('g.001', dict(L=24, g=0.001, r_fric=0.78, r_m=0.97)),
                ('rf.6', dict(L=24, g=0.003, r_fric=0.6, r_m=0.97)),
                ('no friction', dict(L=24, g=0.0, r_fric=0.78, r_m=0.97)),
                ('rm.985', dict(L=24, g=0.003, r_fric=0.78, r_m=0.985))]:
    t = time.time(); F = []
    for o in om:
        k = dict(kw); g = k.pop('g')
        try: F.append(solve_hybrid(M, o, q, m, mode='full', gamma=g * o, **k)['Fout'])
        except Exception: F.append(np.nan)
    F = np.array(F)
    print('q=%g m=%+d %-28s gm|F|=%.3e mean|F|=%.3e (%.0fs)' % (q, m, lab, gm(F), np.nanmean(np.abs(F)), time.time() - t), flush=True)
