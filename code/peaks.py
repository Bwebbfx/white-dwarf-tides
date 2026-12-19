"""Resonance-peak refinement and envelope fitting for erratic F(omega)."""
import numpy as np
from scipy.optimize import minimize_scalar


def local_max_idx(F):
    a = np.abs(F)
    return np.where((a[1:-1] > a[:-2]) & (a[1:-1] >= a[2:]))[0] + 1


def refine_peaks(func, om, F, maxpeaks=400):
    """func(omega_array) -> F array.  Returns refined (omega_peak, F_peak)."""
    idx = local_max_idx(F)
    if len(idx) > maxpeaks:
        idx = idx[np.argsort(np.abs(F[idx]))[::-1][:maxpeaks]]
        idx.sort()
    op, Fp = [], []
    for i in idx:
        lo, hi = np.log(om[i - 1]), np.log(om[i + 1])
        f = lambda x: -np.log(max(abs(func(np.array([np.exp(x)]))[0]), 1e-300))
        r = minimize_scalar(f, bounds=(lo, hi), method='bounded', options=dict(xatol=1e-7))
        op.append(np.exp(r.x)); Fp.append(np.exp(-r.fun))
    return np.array(op), np.array(Fp)


def upper_envelope(om, Fp, nbins=12, lo=None, hi=None):
    """Max of |F| peaks in log-omega bins -> points for power-law fit."""
    lo = om.min() if lo is None else lo
    hi = om.max() if hi is None else hi
    edges = np.logspace(np.log10(lo), np.log10(hi), nbins + 1)
    xs, ys = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        s = (om >= a) & (om < b)
        if s.sum():
            j = np.argmax(np.abs(Fp[s]))
            xs.append(om[s][j]); ys.append(abs(Fp[s][j]))
    return np.array(xs), np.array(ys)


def powerfit(x, y, nboot=2000, seed=1):
    lx, ly = np.log10(x), np.log10(y)
    p = np.polyfit(lx, ly, 1)
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(nboot):
        k = rng.integers(0, len(x), len(x))
        if len(np.unique(k)) < 3:
            continue
        bs.append(np.polyfit(lx[k], ly[k], 1)[0])
    return p[0], np.std(bs), 10 ** p[1]
