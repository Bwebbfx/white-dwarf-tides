"""
Diffusive-equilibrium (DE) composition profiles for white-dwarf models.

Each ion species i (H, He, and a C/O "heavy" component with fixed 50/50 mass ratio) is
in force balance (no diffusion velocity, thermal diffusion neglected):

    kT dln n_i/dr = -A_i m_u g + Z_i eE - k dT/dr - d(kT f(Gamma_i))/dr - Z_i d(P_C/n_e)/dr
    eE = -(dP_e/dr)/n_e   (weightless electrons),

with f the Potekhin-Chabrier OCP free energy per ion (linear mixing) and P_C the Coulomb
pressure, so that mu_i^C = kT f(Gamma_i) + Z_i P_C/n_e.  Summed over species this is
hydrostatic equilibrium.  Using dP/dr = -rho g exactly,
    (dP_e/dr)/n_e = -mu_e m_u g - (dP_ion + dP_C + dP_rad)/dr / n_e.
Ratios of number densities then obey first-order ODEs on a given structure; their two
integration constants are fixed by the He and H layer masses.  The structure is rebuilt
with the new profile and the procedure repeated to convergence.
"""
import sys
import numpy as np
from scipy.interpolate import PchipInterpolator, make_interp_spline
from scipy.optimize import brentq
from scipy.integrate import cumulative_trapezoid
sys.path.insert(0, '../wdmodel')
import eos as E
import wd

k_B, m_u = E.k_B, E.m_u
Z, A = E.Z_ion, E.A_ion
# heavy component: 50/50 by mass C/O
XC, XO = 0.5, 0.5
nC, nO = XC / A[2], XO / A[3]
A_hv = (nC * A[2] + nO * A[3]) / (nC + nO)
Z_hv = (nC * Z[2] + nO * Z[3]) / (nC + nO)
Z53_hv = (nC * Z[2] ** (5 / 3) + nO * Z[3] ** (5 / 3)) / (nC + nO)


def f_ion(Z53, Gam_e):
    return E.ocp_f(Z53 * Gam_e)


class TabComposition:
    """Composition X(q) tabulated on log10 q, with the attributes wd._make_grid uses."""

    def __init__(self, lq, X, core, trans):
        self.lq = lq
        self.core = core
        self.sp = [PchipInterpolator(lq, X[j], extrapolate=True) for j in range(4)]
        self.xHe, self.wHe, self.xH, self.wH = trans
        self.MHe_frac = None

    def __call__(self, q, deriv=False):
        q = np.atleast_1d(np.asarray(q, float))
        lq = np.clip(np.log10(np.clip(q, 1e-300, 1.0)), self.lq[0], self.lq[-1])
        X = np.array([np.clip(s(lq), 0, 1) for s in self.sp])
        X = X / X.sum(0)
        if deriv:
            dX = np.array([s(lq, 1) for s in self.sp])
            inside = (np.log10(np.clip(q, 1e-300, 1)) > self.lq[0]) & (np.log10(np.clip(q, 1e-300, 1)) < self.lq[-1])
            dX = np.where(inside, dX, 0.0)
            return X, dX
        return X


def de_profile(mod, core, MHe_frac, MH_frac, coulomb=True):
    """Given a structure (dict from wd.build_model, cgs), return the DE composition on its grid."""
    r = mod['r'][1:]; g = mod['g'][1:]; T = mod['T'][1:]; rho = mod['rho'][1:]; P = mod['P'][1:]
    m = mod['m'][1:]; M = mod['M']
    X = np.array([mod['XH'][1:], mod['XHe'][1:], mod['XC'][1:], mod['XO'][1:]])
    th = E.eos_PT(P, T, X, coulomb=coulomb)
    ne = th['ne']; kT = k_B * T
    mue = th['mu_e']
    Gam_e = th['Gamma_e']
    Pion = rho * (X / A[:, None]).sum(0) / m_u * kT
    PC = th.get('P_coul', 0 * P)
    Prad = E.a_rad * T ** 4 / 3
    sp = lambda y: make_interp_spline(r, y, k=3)(r, 1)
    dsmall = (sp(Pion) + sp(PC) + sp(Prad)) / ne
    dPe_ne = -mue * m_u * g - dsmall                       # (dP_e/dr)/n_e
    dPCne = sp(PC / ne)

    def force(Ai, Zi, Z53):
        # per-ion force excluding the common -k dT/dr term
        return -Ai * m_u * g - Zi * dPe_ne - sp(kT * f_ion(Z53, Gam_e)) * (1 if coulomb else 0) \
               - Zi * dPCne * (1 if coulomb else 0)
    F_H = force(A[0], Z[0], Z[0] ** (5 / 3))
    F_He = force(A[1], Z[1], Z[1] ** (5 / 3))
    F_hv = force(A_hv, Z_hv, Z53_hv)
    # dln(n_He/n_hv)/dr and dln(n_H/n_He)/dr
    s1 = cumulative_trapezoid((F_He - F_hv) / kT, r, initial=0.0)
    s2 = cumulative_trapezoid((F_H - F_He) / kT, r, initial=0.0)
    dm = np.gradient(m)

    def comp_from(c1, c2):
        if core == 'CO':
            l1 = np.clip(s1 + c1, -700, 700)
            l2 = np.clip(s2 + c2, -700, 700)
            # number densities relative to heavy: 1, R1, R1 R2  (computed in log space)
            lw = np.vstack([np.log(A[0]) + l1 + l2, np.log(A[1]) + l1, np.log(A_hv) + 0 * l1])
        else:
            l2 = np.clip(s2 + c2, -700, 700)
            lw = np.vstack([np.log(A[0]) + l2, np.log(A[1]) + 0 * l2, -np.inf * np.ones_like(l2)])
        mx = lw.max(0)
        w = np.exp(lw - mx)
        w = w / w.sum(0)
        Xn = np.zeros((4, len(r)))
        Xn[0], Xn[1] = w[0], w[1]
        Xn[2], Xn[3] = XC * w[2], XO * w[2]
        return Xn

    def masses(c1, c2):
        Xn = comp_from(c1, c2)
        return (Xn[1] * dm).sum() / M, (Xn[0] * dm).sum() / M

    # solve for c1, c2 (nested 1D root finding; H mass depends weakly on c1)
    c1 = 0.0
    for it in range(30):
        c2 = brentq(lambda c: np.log(masses(c1, c)[1] / MH_frac), -800, 800, xtol=1e-12) if MH_frac else -800
        if core != 'CO':
            break
        c1n = brentq(lambda c: np.log(masses(c, c2)[0] / MHe_frac), -800, 800, xtol=1e-12)
        if abs(c1n - c1) < 1e-10:
            c1 = c1n
            break
        c1 = c1n
    Xn = comp_from(c1, c2)
    return dict(r=r, X=Xn, q=1 - m / M, s1=s1, s2=s2, dlnR1=(F_He - F_hv) / kT, dlnR2=(F_H - F_He) / kT,
                masses=masses(c1, c2))


def tab_from(prof, core):
    q = prof['q']
    keep = q > 1e-14
    lq = np.log10(q[keep])[::-1]
    X = prof['X'][:, keep][:, ::-1]
    lq, iu = np.unique(lq, return_index=True)
    X = X[:, iu]

    def centre_width(y):
        # location where y crosses 0.5 and 10-90% width converted to tanh w
        i = np.argmin(np.abs(y - 0.5))
        lo = np.interp(0.1, y[::-1] if y[0] > y[-1] else y, lq[::-1] if y[0] > y[-1] else lq)
        hi = np.interp(0.9, y[::-1] if y[0] > y[-1] else y, lq[::-1] if y[0] > y[-1] else lq)
        return lq[i], max(abs(hi - lo) / 4.394, 0.01)
    trans = [None, None, None, None]
    if core == 'CO':
        xHe, wHe = centre_width(X[2] + X[3])    # heavy fraction
        trans[0], trans[1] = xHe, wHe
    if X[0].max() > 0.5:
        xH, wH = centre_width(X[0])
        trans[2], trans[3] = xH, wH
    return TabComposition(lq, X, core, trans), trans


def build_de_model(M=0.6, Tc=1e7, core='CO', MHe_frac=1e-2, MH_frac=1e-4, n_iter=4, verbose=True,
                   coulomb=True, **kw):
    mod = wd.build_model(M=M, Tc=Tc, core=core, MHe_frac=MHe_frac, MH_frac=MH_frac,
                         widths=(0.15, 0.15), verbose=False, coulomb=coulomb, **kw)
    hist = []
    orig = wd.Composition
    for it in range(n_iter):
        prof = de_profile(mod, core, MHe_frac, MH_frac, coulomb=coulomb)
        comp, trans = tab_from(prof, core)
        hist.append(trans)
        if verbose:
            print('  DE iter %d: transitions (log q centre, tanh-equivalent width): %s  R=%.5e' %
                  (it, ['%.3f' % t if t is not None else None for t in trans], mod['R']), flush=True)
        wd.Composition = lambda *a, **k: comp
        try:
            mod = wd.build_model(M=M, Tc=Tc, core=core, MHe_frac=MHe_frac, MH_frac=MH_frac,
                                 widths=(trans[1] or 0.15, trans[3] or 0.15), verbose=False,
                                 coulomb=coulomb, **kw)
        finally:
            wd.Composition = orig
    mod['DE_trans'] = np.array([t if t is not None else np.nan for t in trans])
    mod['DE_prof_q'] = prof['q']; mod['DE_prof_X'] = prof['X']
    return mod, prof, hist
