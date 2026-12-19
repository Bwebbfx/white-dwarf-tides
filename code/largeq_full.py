"""Retrograde g-wave band vs q with full Coriolis (window above the r-wave cut-off)."""
import sys, time, pickle; sys.path.insert(0, '.')
import numpy as np
from tides import Model
from corehyb import solve_hybrid
M = Model(sys.argv[1]); tag = sys.argv[2]
om = np.logspace(np.log10(0.03), np.log10(0.04), 8)
gm = lambda a: np.exp(np.nanmean(np.log(np.abs(a[np.abs(a) > 0])))) if np.any(np.abs(a) > 0) else np.nan
rows = []
for q in [1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0]:
    t = time.time()
    Ff = np.array([solve_hybrid(M, o, q, -2, L=24, mode='full', gamma=0.003 * o, r_m=0.97, r_fric=0.78)['Fout'] for o in om])
    Ft = np.array([solve_hybrid(M, o, q, -2, L=24, mode='tar')['F'] for o in om])
    rows.append(dict(q=q, om=om, Ff=Ff, Ft=Ft))
    print('q=%5.1f  full gm=%.3e  TAR gm=%.3e  ratio=%.2e (%.0fs)' % (q, gm(Ff), gm(Ft), gm(Ff) / gm(Ft), time.time() - t), flush=True)
    pickle.dump(rows, open('../out/largeq_full_%s.pkl' % tag, 'wb'))
