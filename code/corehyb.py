"""
Hybrid tidal solver: full-Coriolis (non-traditional) spectral treatment of the core
(r < r_m) matched, through the Hough basis, to the traditional-approximation (TAR)
envelope solution of tides.py (outgoing waves at r_out).

mode='full' : complete Coriolis force on the dynamical tide in the core.
mode='tar'  : Fuller & Lai (2014) TAR in the core as well (validation: must reproduce
              the Hough-by-Hough TAR solver).
gamma       : Rayleigh friction rate (in units of sqrt(GM/R^3)); inertia omega^2 ->
              omega(omega + i gamma) in the core.
"""
import ctypes, os
import numpy as np
from tides import Model, _lib as _tlib, NQ, NS, NV, W22SQ
from hough import Qcoef

HERE = os.path.dirname(os.path.abspath(__file__))
_core = ctypes.CDLL(os.path.join(HERE, 'libcore.so'))
_dp = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
_core.core_integrate.argtypes = [ctypes.c_int, _dp, _dp, _dp, ctypes.c_int, _dp, _dp, _dp, _dp, _dp,
                                 ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
                                 ctypes.c_double, ctypes.c_double, _dp, ctypes.c_int, _dp, _dp, _dp, ctypes.c_int, ctypes.c_double]
_core.core_integrate.restype = ctypes.c_int
_ip = np.ctypeslib.ndpointer(dtype=np.int32, flags='C_CONTIGUOUS')


def cmat(Mx):
    """complex matrix -> column-major interleaved float64 buffer"""
    return np.ascontiguousarray(np.asfortranarray(Mx).ravel(order='F').view(np.float64)) \
        if Mx.ndim == 2 else np.ascontiguousarray(Mx.astype(complex).view(np.float64))


def spectral_mats(q, m, L, w2c, om):
    am = abs(m)
    lw = am + 2 * np.arange(L); lt = am + 1 + 2 * np.arange(L)
    Lw = np.diag(lw * (lw + 1.0)); Lt = np.diag(lt * (lt + 1.0))
    C = np.zeros((L, L)); E = np.zeros((L, L)); G = np.zeros((L, L))
    for i, l in enumerate(lw):
        if i >= 1:
            C[i, i - 1] = (l * l - 1) * Qcoef(l, m)
            G[i, i - 1] = (l - 1) * Qcoef(l, m)
        C[i, i] = l * (l + 2) * Qcoef(l + 1, m)
        G[i, i] = -(l + 2) * Qcoef(l + 1, m)
    for j, l in enumerate(lt):
        E[j, j] = (l + 1) * Qcoef(l, m)
        if j + 1 < L:
            E[j, j + 1] = -l * Qcoef(l + 1, m)
    qt = q * om ** 2 / w2c                     # complex q with friction
    K = np.block([[Lw + qt * m * np.eye(L), -1j * qt * C], [1j * qt * C.T, Lt + qt * m * np.eye(L)]])
    P = np.linalg.inv(K)
    Pss, Pst, Pts, Ptt = P[:L, :L], P[:L, L:], P[L:, :L], P[L:, L:]
    Sphi = Pss @ Lw / w2c
    Sx = -qt * m * Pss + 1j * qt * Pst @ E
    Tphi = Pts @ Lw / w2c
    Tx = -qt * m * Pts + 1j * qt * Ptt @ E
    return dict(lw=lw, Lw=Lw, Sphi=Sphi, Sx=Sx, Tphi=Tphi, Tx=Tx, G=G)


def hough_basis(q, m, L, om):
    """TAR Hough functions in the same Legendre basis (no friction): lam_k, w_k (columns), h_k, g_k."""
    S = spectral_mats(q, m, L, om ** 2 + 0j, om)
    Mh = (S['Lw'] @ S['Sphi']).real * om ** 2         # = Lw Pss Lw, eigenvalues lambda_k
    Mh = 0.5 * (Mh + Mh.T)
    lam, V = np.linalg.eigh(Mh)
    sgn = np.where(V[0] >= 0, 1.0, -1.0); V = V * sgn
    h = V[0].copy()
    gvec = -(S['Lw'] @ S['Sx'][:, 0]).real            # TAR forcing of continuity: -g xr / r
    g = V.T @ gvec
    return lam, V, h, g


def _env_raw(model, om, lam, start, r_m, r_out, rtol):
    """Integrate the TAR envelope equations of one Hough mode from r_m (homogeneous start
    'rigid' = (u,xi)=(1,0) or 'free' = (0,1)), particular parts start at zero, no orthogonalisation."""
    alpha = np.array([-999.0 if start == 'rigid' else -998.0])
    rout = np.array([r_out])
    yre = np.zeros(NV); yim = np.zeros(NV); hs = np.zeros(1); steps = np.zeros(1, np.int32)
    _tlib.integrate_batch(model.n, model.r, model.F, model.dF, 1, np.array([om]), np.array([lam]), alpha,
                          float(r_m), float(rtol), 1, rout, yre, yim, hs, steps, 8000000)
    Y = (yre + 1j * yim).reshape(NS, 3)
    Y[0] *= np.exp(hs[0])
    return Y, steps[0]


def _local(model, r, om, lam, coefs, m, q):
    N2, a11, gc2, ic2, xr, xp, rho = model.bg(r)
    w2 = om ** 2
    a12 = w2 - N2; a21 = lam / (r * r * w2) - ic2; a22 = gc2 - 2.0 / r
    tr = a11 + a22; det = a11 * a22 - a12 * a21
    disc = np.sqrt(complex(tr * tr / 4 - det))
    k1, k2 = tr / 2 + disc, tr / 2 - disc
    if abs(k1.imag) > 1e-12 * abs(k1):
        kk = k1 if k1.imag < 0 else k2          # outgoing (group velocity outward)
        prop = True
    else:
        kk = k1 if k1.real < k2.real else k2    # decaying outward
        prop = False
    v0, v1 = a12 + 0j, kk - a11
    h, B, g = coefs
    bu = h * w2 * xr + B * w2 * xp
    bx = -6 * h * xp / r - g * xr / r
    ul = -(a22 * bu - a12 * bx) / det
    xl = -(-a21 * bu + a11 * bx) / det
    return v0, v1, ul, xl, prop, rho


def _mats(q, m, L, w2c, om, mode):
    S = spectral_mats(q, m, L, w2c, om)
    Lw = S['Lw']; e0 = np.zeros(L); e0[0] = 1.0
    if mode == 'full':
        Rphi = q * m * om ** 2 * S['Sphi'] - 1j * q * om ** 2 * S['G'] @ S['Tphi']
        Rx = q * m * om ** 2 * S['Sx'] - 1j * q * om ** 2 * S['G'] @ S['Tx']
        LSphi = Lw @ S['Sphi']; LSx = Lw @ S['Sx']
        Bpr = w2c * e0 + Rx @ e0; Bpp = 0 * e0; Bxr = LSx @ e0; Bxp = -6.0 * e0
    else:
        Rphi = np.zeros((L, L), complex); Rx = np.zeros((L, L), complex)
        LSphi = Lw @ S['Sphi']; LSx = np.zeros((L, L), complex)
        Bpr = w2c * e0; Bpp = q * m * om ** 2 * e0; Bxr = Lw @ S['Sx'] @ e0; Bxp = -6.0 * e0
    Sxd = S['Sx'] if mode == 'full' else np.zeros((L, L), complex)
    Txd = S['Tx'] if mode == 'full' else np.zeros((L, L), complex)
    Dm = np.concatenate([cmat(S['Sphi'].astype(complex)), cmat(Sxd.astype(complex)), cmat(S['Tphi'].astype(complex)),
                         cmat(Txd.astype(complex)), cmat((S['Sx'] @ e0).astype(complex)), cmat((S['Tx'] @ e0).astype(complex))])
    Bv = np.concatenate([Bpr, Bpp, Bxr, Bxp]).astype(complex)
    return dict(S=S, Rphi=cmat(Rphi.astype(complex)), Rx=cmat(Rx.astype(complex)), LSphi=cmat(LSphi.astype(complex)),
                LSx=cmat(LSx.astype(complex)), Bv=np.ascontiguousarray(Bv.view(np.float64)), Dm=np.ascontiguousarray(Dm),
                Lwd=np.ascontiguousarray(np.diag(Lw).astype(float)))


def solve_hybrid(model, om, q, m, L=20, mode='full', gamma=0.0, r_c=1e-3, r_m=0.8, r_out=0.99,
                 lam_cut=3e4, rtol=1e-7, start='hough', wphi=None, maxsteps=3000000, return_modes=False,
                 r_fric=None):
    """r_fric: friction gamma applied only for r < r_fric (default: whole core, r < r_m)."""
    w2c = om * (om + 1j * gamma)
    r_f = r_m if (r_fric is None or r_fric >= r_m) else r_fric
    A1 = _mats(q, m, L, w2c, om, mode)
    S = A1['S']
    lam, V, h, g = hough_basis(q, m, L, om)
    Lw = S['Lw']
    Y = np.zeros((2 * L, L + 1), complex)
    if start == 'hough':
        lamc = lam.astype(complex)
        al = -1.5 + 0.5 * np.sqrt(1 + 4 * lamc)
        for k in range(L):
            u = r_c * w2c / (al[k] + 1)
            Y[:L, k] = V[:, k] * u; Y[L:, k] = V[:, k]
    else:
        for j, l in enumerate(S['lw']):
            Y[j, j] = r_c * w2c / l; Y[L + j, j] = 1.0
    if wphi is None:
        wphi = 1.0 / (om * 0.2)
    Ybuf = np.ascontiguousarray(np.asfortranarray(Y).ravel(order='F').view(np.float64))
    Sacc = np.zeros(2 * (L + 1) ** 2)
    segs = [(r_c, r_f, A1, w2c, 0, 1.0)]
    if r_f < r_m:
        A2 = _mats(q, m, L, om ** 2 + 0j, om, mode)
        segs.append((r_f, r_m, A2, om ** 2 + 0j, 1, 0.0))
    steps = 0
    for (ra, rb, A, w2s, keep, pw) in segs:
        st = _core.core_integrate(model.n, model.r, model.F, model.dF, L, A['Rphi'], A['Rx'], A['LSphi'], A['LSx'],
                                  A['Bv'], w2s.real, w2s.imag, float(ra), float(rb), float(rtol), float(wphi), Ybuf,
                                  maxsteps, A['Dm'], A['Lwd'], Sacc, keep, pw)
        if st < 0:
            raise RuntimeError('core integration exceeded maxsteps')
        steps += st
    Y = Ybuf.view(complex).reshape((2 * L, L + 1), order='F')
    Yh, Yp = Y[:, :L], Y[:, L]
    # Hough-basis values at r_m
    Wt = V.T
    Uh, Xh = Wt @ Yh[:L], Wt @ Yh[L:]
    Up, Xp = Wt @ Yp[:L], Wt @ Yp[L:]
    rows = np.zeros((L, L), complex); rhs = np.zeros(L, complex)
    info = []
    tmp_ortho = _tlib.set_ortho
    _tlib.set_ortho(0)
    try:
        for k in range(L):
            coefs = (h[k], m * q * h[k], g[k])
            if 0 < lam[k] <= lam_cut:
                Y1, s1 = _env_raw(model, om, lam[k], 'rigid', r_m, r_out, 1e-9)
                Y2, s2 = _env_raw(model, om, lam[k], 'free', r_m, r_out, 1e-9)
                H1, H2 = Y1[0, :2], Y2[0, :2]
                Ypk = coefs[0] * Y1[1, :2] + coefs[1] * Y1[2, :2] + coefs[2] * Y1[3, :2]
                v0, v1, ul, xl, prop, rho = _local(model, r_out, om, lam[k], coefs, m, q)
                ell = np.array([v1, -v0])
                a_, b_ = ell @ H1, ell @ H2
                c_ = -ell @ (Ypk - np.array([ul, xl]))
                info.append(dict(k=k, kind='env', H1=H1, H2=H2, Yp=Ypk, loc=(ul, xl), rho=rho, prop=prop))
            else:
                v0, v1, ul, xl, prop, rho = _local(model, r_m, om, lam[k], coefs, m, q)
                a_, b_ = v1, -v0
                c_ = v1 * ul - v0 * xl
                info.append(dict(k=k, kind='loc', loc=(ul, xl), rho=rho, prop=prop))
            rows[k] = a_ * Uh[k] + b_ * Xh[k]
            rhs[k] = c_ - a_ * Up[k] - b_ * Xp[k]
    finally:
        _tlib.set_ortho(1)
    a = np.linalg.solve(rows, rhs)
    Um = Uh @ a + Up; Xm = Xh @ a + Xp
    F = np.zeros(L)
    for k, d in enumerate(info):
        if d['kind'] == 'env':
            y = d['Yp'] + Um[k] * d['H1'] + Xm[k] * d['H2'] - np.array(d['loc'])
            F[k] = W22SQ * 2 * m * r_out ** 2 * d['rho'] * np.imag(np.conj(y[0]) * y[1])
        elif d['prop']:
            y = np.array([Um[k], Xm[k]]) - np.array(d['loc'])
            F[k] = W22SQ * 2 * m * r_m ** 2 * d['rho'] * np.imag(np.conj(y[0]) * y[1])
    Sm = Sacc.view(complex).reshape((L + 1, L + 1), order='F')
    cvec = np.concatenate([a, [1.0]])
    Iq = np.real(np.conj(cvec) @ Sm @ cvec)            # int_rc^rm rho r^2 oint |xi|^2 dA dr
    Dcore = W22SQ * 2 * m * gamma * om * Iq
    out = dict(F=F.sum() + Dcore, Fout=F.sum(), Dcore=Dcore, Fk=F, lam=lam, h=h, g=g, steps=steps, Um=Um, Xm=Xm)
    return out
