"""Rotating torque maps F(omega, q) per Hough branch, using the TAR forced solver."""
import sys, os, pickle, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.interpolate import interp1d
from multiprocessing import Pool
from tides import Model, solve, F_from_parts

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'out')
BR = pickle.load(open(os.path.join(OUT, 'hough_log.pkl'), 'rb'))
MSIGN = {'pro_k0': 2, 'pro_k2': 2, 'ret_k0': -2, 'ret_k2': -2, 'ret_r': -2}


def branch_funcs(name):
    b = BR[name]
    q = b['q']
    qu, iu = np.unique(q, return_index=True)
    s = iu[qu > 0]
    lq = np.log10(q[s])
    f = {k: interp1d(lq, b[k][s], kind='cubic', bounds_error=False, fill_value=np.nan)
         for k in ['lam', 'h', 'g']}
    return lambda qq: (float(f['lam'](np.log10(qq))), float(f['h'](np.log10(qq))),
                       float(f['g'](np.log10(qq))))


_M = {}


def _model(path):
    if path not in _M:
        _M[path] = Model(path)
    return _M[path]


def one_q(args):
    path, branch, q, om, r_out, r_in, root, rtol = args
    M = _model(path)
    lam, h, g = branch_funcs(branch)(q)
    m = MSIGN[branch]
    nan = np.full(len(om), np.nan)
    if not np.isfinite(lam) or lam <= 0:
        return dict(q=q, lam=lam, h=h, g=g, F=nan, Fstd=nan, FA=nan, FB=nan, FC=nan, steps=nan)
    coefs = np.tile([h, m * q * h, g], (len(om), 1))
    res = solve(M, om, lam, m, coefs, r_out=r_out, r_in=r_in, root=root, rtol=rtol)
    return dict(q=q, lam=lam, h=h, g=g,
                F=F_from_parts(res, [h, m * q * h, g]),
                Fstd=F_from_parts(res, [h, 0, 0]),          # without the new forcing terms
                FnoB=F_from_parts(res, [h, 0, g]),
                FnoC=F_from_parts(res, [h, m * q * h, 0]),
                steps=res['steps'], kout=res['kout'])


def run_map(path, branch, qs, om, r_out=0.99, r_in=1e-3, root=+1, rtol=1e-8, nproc=2):
    args = [(path, branch, float(q), om, r_out, r_in, root, rtol) for q in qs]
    t = time.time()
    if nproc > 1:
        with Pool(nproc) as p:
            rows = p.map(one_q, args, chunksize=1)
    else:
        rows = [one_q(a) for a in args]
    out = {k: np.array([r[k] for r in rows]) for k in ['q', 'lam', 'h', 'g']}
    for k in ['F', 'Fstd', 'FnoB', 'FnoC', 'steps']:
        out[k] = np.array([r.get(k, np.full(len(om), np.nan)) for r in rows])
    out['om'] = om
    out['time'] = time.time() - t
    return out
