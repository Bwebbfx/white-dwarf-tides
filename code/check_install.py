"""Quick check that the build works: recomputes reference values from the verification plan.

Run from the code/ folder after ../build.sh:   python3 check_install.py
Takes about 15 seconds. Every line should end in "ok".
"""
import sys, time
sys.path.insert(0, '.')
import numpy as np

t0 = time.time()
bad = 0


def report(label, got, want, rtol):
    global bad
    ok = abs(got - want) <= rtol * abs(want)
    bad += not ok
    print('%-44s got %-12.6g want %-12.6g %s' % (label, got, want, 'ok' if ok else 'MISMATCH'))


# Check 1: Hough eigenvalues and overlaps (verification plan, Check 1 table, with one more digit where needed)
from hough import eigen_all, overlaps
cases = [  # (q, m, lambda, h, g, label)
    (1, 2, 4.88011, 0.99751, 1.87543, 'prograde k=0, q=1'),
    (10, 2, 4.10164, 0.80960, 15.83492, 'prograde k=0, q=10'),
    (1, -2, 11.1290, 0.96961, -2.90884, 'retrograde k=0, q=1'),
    (10, -2, 865.810, 0.0385756, -150.41202, 'retrograde k=0, q=10'),
    (1, -2, 41.3329, 0.21501, -0.64502, 'retrograde k=2, q=1'),
    (10, -2, 0.269943, 0.90339, -3.80755, 'r-wave k=-2, q=10'),
]
for q, m, lam_ref, h_ref, g_ref, label in cases:
    lam, V, lw, lt = eigen_all(q, m, N=200)
    i = int(np.argmin(abs(lam - lam_ref)))
    h, g, _, _ = overlaps(lam[i], V[:, i], q, m, lw, lt)
    report('lambda  ' + label, lam[i], lam_ref, 1e-5)
    report('h       ' + label, h, h_ref, 1e-4)
    report('g       ' + label, g, g_ref, 1e-4)

# Check 2: non-rotating torque, baseline model, against the stored scan
from tides import Model, solve
M = Model('../models/co06_hot_w002.npz')
d = np.load('../out/nonrot_co06_hot_w002.npz')
idx = [300, 800, 1500]
F = solve(M, d['om'][idx], 6.0, 2, np.tile([1, 0, 0], (len(idx), 1)))['Fflux']
for k, i in enumerate(idx):
    report('non-rotating F, omega_hat=%.5f' % d['om'][i], abs(F[k]), abs(d['F0.99'][i]), 1e-4)

# Check 4: full Coriolis vs TAR, retrograde q=5, omega_hat=0.03 (one frequency)
from corehyb import solve_hybrid
om = 0.03
full = solve_hybrid(M, om, 5.0, -2, L=24, mode='full', gamma=0.003 * om, r_m=0.97, r_fric=0.78)['Fout']
tar = solve_hybrid(M, om, 5.0, -2, L=24, mode='tar')['F']
report('full-Coriolis F, retrograde q=5, 0.03', abs(full), 2.88153e-11, 1e-3)
report('TAR F (same solver), retrograde q=5, 0.03', abs(tar), 7.28956e-13, 1e-3)

print('\n%s in %.0f s' % ('All checks passed' if bad == 0 else '%d MISMATCH(ES)' % bad, time.time() - t0))
sys.exit(1 if bad else 0)
