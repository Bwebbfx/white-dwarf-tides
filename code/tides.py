"""Python driver for the forced dynamical-tide solver (libtide.so)."""
import ctypes, os
import numpy as np
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
_lib = ctypes.CDLL(os.path.join(HERE, 'libtide.so'))
_dp = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
_ip = np.ctypeslib.ndpointer(dtype=np.int32, flags='C_CONTIGUOUS')
_lib.integrate_batch.argtypes = [ctypes.c_int, _dp, _dp, _dp, ctypes.c_int, _dp, _dp, _dp,
                                 ctypes.c_double, ctypes.c_double, ctypes.c_int, _dp,
                                 _dp, _dp, _dp, _ip, ctypes.c_int]
_lib.bg_at.argtypes = [ctypes.c_int, _dp, _dp, _dp, ctypes.c_double, _dp]
_lib.set_fcut.argtypes = [ctypes.c_double, ctypes.c_double]
_lib.set_ortho.argtypes = [ctypes.c_int]
_lib.set_damp.argtypes = [ctypes.c_double, ctypes.c_double]


_lib.set_damp_profile.argtypes = [ctypes.c_int, _dp, _dp]
_DPKEEP = []


def set_damp_profile(r=None, k=None):
    """Physical radiative damping: N^2 -> N^2 (1 - i K k_r^2/omega), with K k_r^2/omega = k(r) lam/omega^3,
    k(r) = K_hat N_hat^2 / r_hat^2 tabulated on r.  Call with None to switch off."""
    if r is None:
        _lib.set_damp_profile(0, np.zeros(1), np.zeros(1)); return
    r = np.ascontiguousarray(r, float); k = np.ascontiguousarray(k, float)
    _DPKEEP[:] = [r, k]
    _lib.set_damp_profile(len(r), r, k)


def set_damping(r=2.0, delta=0.0):
    _lib.set_damp(float(r), float(delta))


def set_forcing_window(r=-1.0, w=0.02):
    """Diagnostic only: multiply the tidal forcing by 0.5(1+tanh((r'-r)/w)); r<0 disables."""
    _lib.set_fcut(float(r), float(w))
NQ, NS, NV = 7, 4, 12
W22SQ = 3 * np.pi / 10.0          # W_{22}^2


class Model:
    def __init__(self, path, rmin=1e-5):
        d = np.load(path)
        G = 6.674e-8
        M = float(d['M']); R = float(d['R'])
        self.M, self.R, self.name = M, R, os.path.basename(path)
        self.wdyn = np.sqrt(G * M / R ** 3)
        r = d['r'] / R
        keep = r > rmin
        # drop duplicate radii
        r = r[keep]
        u, idx = np.unique(r, return_index=True)
        r = u
        sel = np.where(keep)[0][idx]
        rho = d['rho'][sel] * R ** 3 / M
        g = d['g'][sel] * R ** 2 / (G * M)
        N2 = d['N2'][sel] / self.wdyn ** 2
        cs2 = d['cs2'][sel] * R / (G * M)
        self.r, self.rho, self.g, self.N2, self.cs2 = r, rho, g, N2, cs2
        self.P = d['P'][sel] * R ** 4 / (G * M ** 2)
        self.m = d['m'][sel] / M
        self.q = 1 - self.m
        self.T = d['T'][sel]
        self.I = float(d['I']) / (M * R * R)
        self.raw = d
        xr = r * r / g
        xp = r * r / g - (2 * np.pi / 3) * rho * r ** 3 / g ** 2
        self.xr, self.xp = xr, xp
        F = np.vstack([N2, N2 / g, g / cs2, 1 / cs2, xr, xp, rho])
        dF = np.vstack([CubicSpline(r, f)(r, 1) for f in F])
        self.F = np.ascontiguousarray(F.ravel())
        self.dF = np.ascontiguousarray(dF.ravel())
        self.n = len(r)

    def bg(self, rr):
        out = np.zeros(NQ)
        _lib.bg_at(self.n, self.r, self.F, self.dF, float(rr), out)
        return out


def frob_alpha(lam, root=+1):
    return -1.5 + root * 0.5 * np.sqrt(1 + 4 * lam)


def solve(model, omega, lam, m, coefs, r_out=0.99, r_in=1e-3, root=+1, rtol=1e-8,
          r_prof=None, maxsteps=4000000, bc='outgoing', r_meas=None):
    """omega, lam: arrays (ncase).  coefs: array (ncase, 3) = (h, m q h, g).
    Returns dict with F (torque integral), Fflux (wave flux at r_out), and per-forcing parts."""
    omega = np.ascontiguousarray(np.atleast_1d(np.asarray(omega, float)))
    lam = np.broadcast_to(np.asarray(lam, float), omega.shape).copy()
    coefs = np.broadcast_to(np.asarray(coefs, float), omega.shape + (3,)).copy()
    nc = len(omega)
    if root == 'rigid':
        alpha = np.full(nc, -999.0)
    elif root == 'free':
        alpha = np.full(nc, -998.0)
    else:
        alpha = frob_alpha(lam, root)
    rout = np.array(sorted(set(([] if r_prof is None else list(r_prof)) + [r_out])), float)
    rout = rout[(rout > r_in) & (rout <= model.r[-1])]
    nout = len(rout)
    yre = np.zeros(nc * nout * NV); yim = np.zeros(nc * nout * NV)
    hs = np.zeros(nc * nout); steps = np.zeros(nc, np.int32)
    _lib.integrate_batch(model.n, model.r, model.F, model.dF, nc, omega, lam, alpha,
                         float(r_in), float(rtol), nout, rout, yre, yim, hs, steps, maxsteps)
    Y = (yre + 1j * yim).reshape(nc, nout, NS, 3)
    iout = int(np.where(np.isclose(rout, r_out))[0][0])
    res = dict(steps=steps, rout=rout)
    # boundary condition at r_out
    B = model.bg(r_out)
    N2, a11, gc2, ic2, xr, xp, rho = B
    ro = r_out
    w2 = omega ** 2
    a12 = w2 - N2
    a21 = lam / (ro * ro * w2) - ic2
    a22 = gc2 - 2.0 / ro
    tr = a11 + a22
    det = a11 * a22 - a12 * a21
    disc = np.sqrt((tr * tr / 4 - det).astype(complex))
    k1 = tr / 2 + disc; k2 = tr / 2 - disc
    kout = np.where(k1.imag < 0, k1, k2)
    v0 = a12 + 0j; v1 = kout - a11
    # local (non-wave) particular solutions: y_loc = -A^{-1} b
    def yloc(bu, bx):
        # A y = -b
        u = (a22 * (-bu) - a12 * (-bx)) / det
        x = (-a21 * (-bu) + a11 * (-bx)) / det
        return u, x
    forc = [(w2 * xr, -6 * xp / ro), (w2 * xp, 0 * w2), (0 * w2, -xr / ro)]
    YH = Y[:, :, 0, :]
    res['parts'] = []
    utot = np.zeros((nc, nout), complex); xtot = np.zeros((nc, nout), complex)
    Ztot = np.zeros((nc, nout), complex)
    uw_out = np.zeros(nc, complex); xw_out = np.zeros(nc, complex)
    cs = []
    gro = B[0] / B[1] if B[1] != 0 else 0.0     # g at r_out (N2 / (N2/g))
    for j in range(3):
        Yj = Y[:, :, j + 1, :]
        ul, xl = yloc(*forc[j])
        if bc == 'reflect':       # Lagrangian pressure perturbation of the dynamical tide = 0
            num = Yj[:, iout, 0] - gro * Yj[:, iout, 1]
            den = YH[:, iout, 0] - gro * YH[:, iout, 1]
        else:
            num = v1 * (Yj[:, iout, 0] - ul) - v0 * (Yj[:, iout, 1] - xl)
            den = v1 * YH[:, iout, 0] - v0 * YH[:, iout, 1]
        c = -num / den
        cs.append(c)
        cj = coefs[:, j][:, None]
        utot += cj * (Yj[:, :, 0] + c[:, None] * YH[:, :, 0])
        xtot += cj * (Yj[:, :, 1] + c[:, None] * YH[:, :, 1])
        Ztot += cj * (Yj[:, :, 2] + c[:, None] * YH[:, :, 2])
        uw_out += coefs[:, j] * (Yj[:, iout, 0] + c * YH[:, iout, 0] - ul)
        xw_out += coefs[:, j] * (Yj[:, iout, 1] + c * YH[:, iout, 1] - xl)
        res.setdefault('uw_parts', []).append(Yj[:, iout, 0] + c * YH[:, iout, 0] - ul)
        res.setdefault('xw_parts', []).append(Yj[:, iout, 1] + c * YH[:, iout, 1] - xl)
    h = coefs[:, 0]
    # torque integral (from r_in to each output radius) and flux
    res['F'] = W22SQ * (-2 * m * h * Ztot[:, iout].imag)
    res['Fflux'] = W22SQ * 2 * m * ro * ro * rho * np.imag(np.conj(uw_out) * xw_out)
    res['Fprof_torque'] = W22SQ * (-2 * m * h[:, None] * Ztot.imag)
    rhoo = np.array([model.bg(x)[6] for x in rout])
    res['Fprof_flux'] = W22SQ * 2 * m * rout ** 2 * rhoo * np.imag(np.conj(utot) * xtot)
    res['u'], res['xi'] = utot, xtot
    res['kout'] = kout
    res['uw_parts'] = np.array(res['uw_parts']).T      # (nc, 3)
    res['xw_parts'] = np.array(res['xw_parts']).T
    res['flux_pref'] = W22SQ * 2 * m * ro * ro * rho
    if r_meas is not None:
        rr, J = wave_flux_profile(model, res, float(omega[0]), float(lam[0]), m, tuple(coefs[0]))
        res['Fmeas'] = J[np.argmin(np.abs(rr - r_meas))]
    return res


def F_from_parts(res, coefs):
    coefs = np.asarray(coefs)
    uw = (res['uw_parts'] * coefs).sum(-1)
    xw = (res['xw_parts'] * coefs).sum(-1)
    return res['flux_pref'] * np.imag(np.conj(uw) * xw)


def wave_flux_profile(model, res, omega, lam, m, coefs):
    """Wave angular-momentum flux J(r) at the output radii, after subtracting the
    first-order local (non-wave) forced response at each radius."""
    rr = res['rout']
    out = []
    w2 = omega ** 2
    h, b, g = coefs
    for k, r in enumerate(rr):
        N2, a11, gc2, ic2, xr, xp, rho = model.bg(r)
        a12 = w2 - N2; a21 = lam / (r * r * w2) - ic2; a22 = gc2 - 2.0 / r
        det = a11 * a22 - a12 * a21
        bu = h * w2 * xr + b * w2 * xp
        bx = -6 * h * xp / r - g * xr / r
        ul = -(a22 * bu - a12 * bx) / det
        xl = -(-a21 * bu + a11 * bx) / det
        u = res['u'][0, k] - ul; x = res['xi'][0, k] - xl
        out.append(W22SQ * 2 * m * r * r * rho * np.imag(np.conj(u) * x))
    return rr, np.array(out)
