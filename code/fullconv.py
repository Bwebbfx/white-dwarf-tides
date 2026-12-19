import sys, time, pickle; sys.path.insert(0, '.')
import numpy as np
from tides import Model
from corehyb import solve_hybrid
M = Model(sys.argv[1]); tag = sys.argv[2]
q, m = float(sys.argv[3]), int(sys.argv[4])
lo, hi = (0.004, 0.05) if (m < 0 and q >= 6) else (0.01, 0.05)
om = np.logspace(np.log10(lo), np.log10(hi), 20)
gm = lambda a: np.exp(np.nanmean(np.log(np.abs(a[np.abs(a) > 0]))))
res = {}
for lab, kw in [('base L24 g.003 rm.80', dict(L=24, gamma=0.003)), ('L32', dict(L=32, gamma=0.003)),
                ('g.001', dict(L=24, gamma=0.001)), ('g.01', dict(L=24, gamma=0.01)),
                ('rm.75', dict(L=24, gamma=0.003, r_m=0.75)), ('rm.82', dict(L=24, gamma=0.003, r_m=0.82))]:
    t = time.time(); F = []
    for o in om:
        k = dict(kw); g = k.pop('gamma')
        try: F.append(solve_hybrid(M, o, q, m, mode='full', gamma=g * o, **k)['Fout'])
        except Exception as e: F.append(np.nan)
    F = np.array(F); res[lab] = F
    print('q=%g m=%+d %-22s gm|F|=%.3e mean|F|=%.3e (%.0fs)' % (q, m, lab, gm(F), np.nanmean(np.abs(F)), time.time() - t), flush=True)
pickle.dump(dict(om=om, res=res), open('../out/fullconv_%s_%g_%d.pkl' % (tag, q, m), 'wb'))
