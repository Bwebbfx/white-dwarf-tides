"""Spin-down table with the full-Coriolis core (hybrid), window +-5% in omega (geo-mean and mean)."""
import sys, time, pickle; sys.path.insert(0, '.')
import numpy as np
from tides import Model
from corehyb import solve_hybrid
G = 6.674e-8; Msun = 1.989e33
M = Model(sys.argv[1]); tag = sys.argv[2]
Ps = [int(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 else [5, 10, 20, 40]
Mc = 0.6 * Msun; I = M.I * M.M * M.R ** 2
import os
fn = '../out/spindown_full_%s.pkl' % tag
rows = pickle.load(open(fn, 'rb')) if os.path.exists(fn) else []
done = {(r['P'], r['x']) for r in rows}
for P in Ps:
    Om = 2 * np.pi / (P * 60); a = (G * (M.M + Mc) / Om ** 2) ** (1 / 3); T0 = G * Mc ** 2 / a * (M.R / a) ** 5
    for x in [0.5, 0.6, 0.7, 0.8, 0.9]:
        if (P, x) in done: continue
        Oms = Om / x; omh = 2 * (Oms - Om) / M.wdyn; q = 2 * Oms / (2 * (Oms - Om))
        oms = omh * np.exp(np.linspace(-0.05, 0.05, 11))
        t = time.time(); Ff = []; Ft = []
        for o in oms:
            try: Ff.append(solve_hybrid(M, o, q, -2, L=24, mode='full', gamma=0.003 * o, r_m=0.97, r_fric=0.78)['Fout'])
            except Exception: Ff.append(np.nan)
            try: Ft.append(solve_hybrid(M, o, q, -2, L=24, mode='tar')['F'])
            except Exception: Ft.append(np.nan)
        Ff = np.abs(np.array(Ff)); Ft = np.abs(np.array(Ft))
        gm = lambda a: np.exp(np.nanmean(np.log(a[a > 0]))) if np.any(a > 0) else np.nan
        row = dict(P=P, x=x, q=q, omh=omh, Ffull_gm=gm(Ff), Ffull_mean=np.nanmean(Ff), Ftar_gm=gm(Ft), Ftar_mean=np.nanmean(Ft),
                   T0=T0, I=I, dOm=Oms - Om)
        tsd = lambda F: I * (Oms - Om) / (T0 * F) / 3.156e7
        row['tsd_full_gm'] = tsd(row['Ffull_gm']); row['tsd_full_mean'] = tsd(row['Ffull_mean'])
        row['tsd_tar_gm'] = tsd(row['Ftar_gm'])
        rows.append(row)
        print('P=%2d x=%.1f q=%5.2f omh=%.4f  F full gm=%.2e mean=%.2e | TAR gm=%.2e  -> t_sd full(gm)=%.2e yr full(mean)=%.2e yr TAR(gm)=%.2e yr (%.0fs)' % (
            P, x, q, omh, row['Ffull_gm'], row['Ffull_mean'], row['Ftar_gm'], row['tsd_full_gm'], row['tsd_full_mean'], row['tsd_tar_gm'], time.time() - t), flush=True)
        pickle.dump(rows, open('../out/spindown_full_%s.pkl' % tag, 'wb'))
