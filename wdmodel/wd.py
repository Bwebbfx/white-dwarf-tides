"""
Static white-dwarf structure models for tidal-oscillation calculations (cgs units).

    from wd import build_model
    mod = build_model(M=0.6, Tc=1e7, core='CO', MHe_frac=1e-2, MH_frac=1e-4,
                      widths=(0.15, 0.15))

M is in solar masses (input convenience); everything returned is cgs.

Physics
  * EOS: eos.py (ideal relativistic Fermi-Dirac electrons of arbitrary degeneracy,
    ideal ions, PC2000 OCP liquid Coulomb term with linear mixing, radiation),
    thermodynamically consistent.
  * Composition vs q = 1 - m/M: tanh transitions in log10 q (C/O -> He at
    log10 MHe_frac, He -> H at log10 MH_frac).
  * T(P,X): isothermal core T = Tc joined to the Kramers radiative-zero envelope
    T_env = Tc (P/P_b)^(1/4.25), T = (T_env^-n + Tc^-n)^(-1/n),
    P_b = rho_* k Tc/(mu m_u), rho_* = 2.4e-8 mu_e Tc^1.5 (local mu_e, mu).
  * Newtonian hydrostatic equilibrium integrated from a central series expansion with
    DOP853 (r as independent variable, y = (m, ln(P/Pc), I)), shooting on Pc so that
    m(R) = M; R is where T has fallen to T_surf.
"""
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline
from numpy.polynomial.legendre import leggauss
import eos as E
from eos import G_grav, Msun, Rsun, k_B, m_u, Z_ion, A_ion

LN10 = np.log(10.0)


# ============================================================ composition
class Composition:
    """X(q) = (X_H, X_He, X_C, X_O) with smooth tanh transitions in log10 q."""

    def __init__(self, core="CO", MHe_frac=1e-2, MH_frac=1e-4, widths=(0.15, 0.15), XC_core=0.5):
        self.core = core
        self.MHe_frac = MHe_frac if core == "CO" else None
        self.MH_frac = MH_frac
        self.wHe, self.wH = widths
        self.XC_core = XC_core
        self.xHe = np.log10(MHe_frac) if self.MHe_frac else None
        self.xH = np.log10(MH_frac) if MH_frac else None

    @staticmethod
    def _step(lq, x0, w):
        """f = 1/2 (1 - tanh((lq-x0)/w)) (-> 1 outside, small q) and df/dlq."""
        z = (lq - x0) / w
        t = np.tanh(z)
        f = 0.5 * (1.0 - t)
        df = -0.5 * (1.0 - t * t) / w
        return f, df

    def __call__(self, q, deriv=False):
        q = np.atleast_1d(np.asarray(q, float))
        lq = np.log10(np.clip(q, 1e-300, 1.0))
        one = np.ones_like(lq)
        zero = np.zeros_like(lq)
        if self.xH is not None:
            fH, dfH = self._step(lq, self.xH, self.wH)
        else:
            fH, dfH = zero, zero
        X = np.zeros((4,) + lq.shape)
        dX = np.zeros((4,) + lq.shape)
        if self.core == "CO":
            fHe, dfHe = self._step(lq, self.xHe, self.wHe)
            core = (1.0 - fH) * (1.0 - fHe)
            dcore = -dfH * (1.0 - fHe) - (1.0 - fH) * dfHe
            X[0], dX[0] = fH, dfH
            X[1] = (1.0 - fH) * fHe
            dX[1] = -dfH * fHe + (1.0 - fH) * dfHe
            X[2], dX[2] = self.XC_core * core, self.XC_core * dcore
            X[3], dX[3] = (1.0 - self.XC_core) * core, (1.0 - self.XC_core) * dcore
        elif self.core == "He":
            X[0], dX[0] = fH, dfH
            X[1], dX[1] = 1.0 - fH, -dfH
        else:
            raise ValueError("core must be 'CO' or 'He'")
        if deriv:
            return X, dX
        return X


# ============================================================ temperature law
class TempLaw:
    def __init__(self, Tc, n_join=4.0, n_env=4.25):
        self.Tc, self.n, self.ne = Tc, n_join, n_env

    def Pb(self, X):
        mue, mu = E.mu_e_mu(X)
        rho_star = 2.4e-8 * mue * self.Tc**1.5
        return rho_star * k_B * self.Tc / (mu * m_u)

    @staticmethod
    def dlnPb_dX(X):
        """d ln P_b / dX_j, P_b ~ mu_e/mu = (Ye+Yi)/Ye."""
        Xa, Ye, Yi = E.comp_arrays(X)
        return -(Z_ion / A_ion)[:, None] / Ye + ((Z_ion + 1.0) / A_ion)[:, None] / (Ye + Yi)

    def __call__(self, P, X):
        """Returns T and w = (T/T_env)^n (so dlnT = w/n_env (dlnP - dlnP_b))."""
        Tc, n = self.Tc, self.n
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            Tenv = Tc * (P / self.Pb(X)) ** (1.0 / self.ne)
            y = (Tenv / Tc) ** (-n)
            T = Tc * (1.0 + y) ** (-1.0 / n)
            w = np.where(np.isinf(y), 1.0, y / (1.0 + y))
        return T, w

    def P_of_T(self, T, X):
        """Pressure at which T(P,X) = T (inverse of the law at fixed X)."""
        Tc, n = self.Tc, self.n
        Tenv = (T ** (-n) - Tc ** (-n)) ** (-1.0 / n)
        return self.Pb(X) * (Tenv / Tc) ** self.ne


# ============================================================ structure
def _central_values(Pc, Tc_law, comp, eos_kw):
    Xc = comp(np.array([1.0]))
    Tc, _ = Tc_law(np.array([Pc]), Xc)
    r = E.eos_PT(np.array([Pc]), Tc, Xc, **eos_kw)
    return r, Xc, Tc


def integrate_structure(Pc, Mtot, comp, Tlaw, T_surf=3e4, rtol=1e-11, eos_kw=None,
                        r0=None, dense=False, max_step=np.inf):
    """Integrate outward from the centre for central pressure Pc. Returns dict with the
    solve_ivp solution, the surface radius and mass."""
    eos_kw = eos_kw or {}
    cen, Xc, Tc0 = _central_values(Pc, Tlaw, comp, eos_kw)
    rhoc = cen["rho"][0]
    # characteristic length (pressure scale) for the series start
    Hc = np.sqrt(Pc / (G_grav * rhoc**2))
    if r0 is None:
        r0 = 1e-5 * Hc
    # series: P = Pc + P2 r^2, rho = rhoc + rho2 r^2 (isothermal centre, uniform composition)
    P2 = -2.0 * np.pi / 3.0 * G_grav * rhoc**2
    rho2 = rhoc / (cen["chi_rho"][0] * Pc) * P2
    m0 = 4.0 * np.pi * (rhoc * r0**3 / 3.0 + rho2 * r0**5 / 5.0)
    P0 = Pc + P2 * r0**2
    I0 = 8.0 * np.pi / 3.0 * (rhoc * r0**5 / 5.0 + rho2 * r0**7 / 7.0)
    state = {"eta": cen["eta"][0], "nrhs": 0}

    def rho_of(r, y):
        m = y[0]
        P = Pc * np.exp(min(y[1], np.log(10.0)))      # guard against wild RK trial stages
        q = 1.0 - m / Mtot
        X = comp(np.array([q]))
        T, _ = Tlaw(np.array([P]), X)
        # Runge-Kutta stages of the last step can land far outside the surface
        # (T << T_surf); keep the EOS call in a sane domain there (affects only
        # trial points beyond the surface event).
        T = np.maximum(T, 0.5 * T_surf)
        P = max(P, 1e-2 * Tlaw.P_of_T(T_surf, X)[0])
        rho, eta = E.rho_PT(np.array([P]), T, X, eta0=state["eta"], **eos_kw)
        state["eta"] = eta[0]
        return rho[0], P

    def rhs(r, y):
        state["nrhs"] += 1
        rho, P = rho_of(r, y)
        m = y[0]
        return np.array([4.0 * np.pi * r * r * rho,
                         -G_grav * m * rho / (r * r * P),
                         8.0 * np.pi / 3.0 * rho * r**4])

    def ev_surface(r, y):
        P = Pc * np.exp(y[1])
        q = 1.0 - y[0] / Mtot
        X = comp(np.array([q]))
        T, _ = Tlaw(np.array([P]), X)
        return np.log(T[0] / T_surf)
    ev_surface.terminal = True
    ev_surface.direction = -1

    y0 = np.array([m0, np.log(P0 / Pc), I0])
    atol = np.array([1e-14 * m0, 1e-14, 1e-14 * I0])
    # integrate to "infinity" (event stops it)
    sol = solve_ivp(rhs, (r0, 1e11), y0, method="DOP853", rtol=rtol, atol=atol,
                    events=ev_surface, dense_output=dense, max_step=max_step,
                    first_step=r0 * 0.1)
    if sol.status != 1:
        raise RuntimeError("surface not reached: %s" % sol.message)
    R = sol.t_events[0][0]
    yR = sol.y_events[0][0]
    return dict(sol=sol, R=R, M=yR[0], I=yR[2], Pc=Pc, rhoc=rhoc, r0=r0,
                P_surf=Pc * np.exp(yR[1]), nrhs=state["nrhs"], cen=cen, P2=P2, rho2=rho2)


def _Pe_zeroT(rho, mue):
    x = 1.0088e-2 * (rho / mue) ** (1.0 / 3.0)
    A0 = np.pi * E.m_e**4 * E.c_light**5 / (3.0 * E.h_planck**3)
    return A0 * (x * (2 * x * x - 3) * np.sqrt(1 + x * x) + 3 * np.arcsinh(x))


def shoot(Mtot, comp, Tlaw, T_surf, rtol, eos_kw, verbose=True, mtol=1e-11):
    """Find Pc with m(R) = Mtot (secant on ln Pc)."""
    t0 = time.time()
    rhoc_g = 3.5e6 * (Mtot / (0.6 * Msun)) ** 2
    lnP = np.log(_Pe_zeroT(rhoc_g, 2.0))
    slope = 0.4        # d lnM / d lnPc initial estimate
    hist = []
    rt = 1e-8
    for it in range(60):
        res = integrate_structure(np.exp(lnP), Mtot, comp, Tlaw, T_surf=T_surf, rtol=rt, eos_kw=eos_kw)
        f = np.log(res["M"] / Mtot)
        hist.append((lnP, f, rt))
        if verbose:
            print("   shoot it=%2d rtol=%.0e log10Pc=%.12f  M/Mt-1=% .3e  R=%.6e  nrhs=%d  (%.1fs)" %
                  (it, rt, lnP / LN10, np.expm1(f), res["R"], res["nrhs"], time.time() - t0), flush=True)
        if abs(f) < mtol and rt <= rtol:
            return res, hist
        if abs(f) < 1e-7 and rt > rtol:
            rt = rtol          # switch to full accuracy, re-evaluate here
            continue
        # secant slope from the last two points of equal tolerance
        same = [h for h in hist if h[2] == rt]
        if len(same) >= 2 and abs(same[-1][0] - same[-2][0]) > 0:
            slope = (same[-1][1] - same[-2][1]) / (same[-1][0] - same[-2][0])
        step = -f / slope
        step = np.clip(step, -1.5, 1.5)
        lnP = lnP + step
    raise RuntimeError("shooting did not converge")


# ============================================================ grid + derived quantities
def _make_grid(res, comp, Mtot, Ncore=9000, Nenv=9000, Ntrans=3500, Nsub=400):
    """Grid uniform in s = Ncore r/R + Nenv log(Pc/P)/log(Pc/Ps)
                           + sum_t Ntrans * (1 + tanh((x_t - log10 q)/w_t))/2."""
    sol, R = res["sol"], res["R"]
    ts = sol.t
    # provisional sampling: Nsub points inside every accepted step
    frac = np.linspace(0.0, 1.0, Nsub, endpoint=False)
    rp = (ts[:-1, None] + np.diff(ts)[:, None] * frac).ravel()
    rp = np.concatenate([rp[rp < R], [R]])
    yp = sol.sol(rp)
    lq = np.log10(np.clip(1.0 - yp[0] / Mtot, 1e-300, 1))
    lP = -yp[1] / LN10                          # log10(Pc/P) >= 0
    lPs = -np.log(res["P_surf"] / res["Pc"]) / LN10
    s = Ncore * rp / R + Nenv * lP / lPs
    trans = []
    if comp.xHe is not None:
        trans.append((comp.xHe, comp.wHe))
    if comp.xH is not None:
        trans.append((comp.xH, comp.wH))
    for x0, w in trans:
        s = s + Ntrans * 0.5 * (1.0 + np.tanh((x0 - lq) / w))
    s = s - s[0]
    s = np.maximum.accumulate(s)
    Ntot = int(Ncore + Nenv + Ntrans * len(trans))
    sk = np.linspace(0.0, s[-1], Ntot)
    rk = np.interp(sk, s, rp)
    rk[0], rk[-1] = rp[0], R
    rk = np.unique(rk)
    return rk


def _exterior_mass(r, rho_fun, Mint):
    """m_ext(r_k) = int_{r_k}^R 4 pi r^2 rho dr by per-interval 6-pt Gauss-Legendre,
    accumulated from the surface inward (no cancellation at small q)."""
    xi, wi = leggauss(6)
    a, b = r[:-1], r[1:]
    mid, half = 0.5 * (a + b), 0.5 * (b - a)
    nodes = (mid[:, None] + half[:, None] * xi).ravel()
    vals = 4 * np.pi * nodes**2 * rho_fun(nodes)
    seg = (vals.reshape(-1, 6) * wi).sum(axis=1) * half
    mext = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    return mext


def build_model(M=0.6, Tc=1e7, core="CO", MHe_frac=1e-2, MH_frac=1e-4, widths=(0.15, 0.15),
                XC_core=0.5, T_surf=3e4, n_join=4.0, n_env=4.25, coulomb=True, radiation=True,
                rtol=1e-11, Ncore=9000, Nenv=9000, Ntrans=3500, r_center_thermo=0.02,
                verbose=True):
    """Build a WD model. M in Msun, everything else cgs. Returns dict of arrays + scalars."""
    t0 = time.time()
    Mtot = M * Msun
    comp = Composition(core, MHe_frac, MH_frac, widths, XC_core)
    Tlaw = TempLaw(Tc, n_join, n_env)
    eos_kw = dict(coulomb=coulomb, radiation=radiation)
    if verbose:
        print("build_model: M=%.3f Msun Tc=%.2e core=%s MHe=%s MH=%s widths=%s" %
              (M, Tc, core, MHe_frac if core == "CO" else None, MH_frac, widths), flush=True)
    res, hist = shoot(Mtot, comp, Tlaw, T_surf, rtol, eos_kw, verbose)
    # final integration with dense output
    res = integrate_structure(res["Pc"], Mtot, comp, Tlaw, T_surf=T_surf, rtol=rtol,
                              eos_kw=eos_kw, dense=True)
    sol, R, Pc = res["sol"], res["R"], res["Pc"]
    # ---- grid
    rk = _make_grid(res, comp, Mtot, Ncore, Nenv, Ntrans)
    y = sol.sol(rk)
    m = y[0]
    P = Pc * np.exp(y[1])
    Iint = y[2]
    # prepend exact centre
    r = np.concatenate([[0.0], rk])
    m = np.concatenate([[0.0], m])
    P = np.concatenate([[Pc], P])
    Iint = np.concatenate([[0.0], Iint])
    q_struct = 1.0 - m / Mtot              # the q used for composition in the structure
    X, dXdlq = comp(q_struct, deriv=True)
    T, wT = Tlaw(P, X)
    th = _eos_chunks(P, T, X, eos_kw)
    rho = th["rho"]
    # ---- derived
    g = np.zeros_like(r)
    g[1:] = G_grav * m[1:] / r[1:] ** 2
    cs2 = th["Gamma1"] * P / rho
    # d log10 q / d ln P along the profile:  dm/dlnP = -4 pi r^4 P/(G m)
    dlq_dlnP = np.zeros_like(r)
    qcl = np.maximum(q_struct[1:], 1e-300)
    dlq_dlnP[1:] = 4 * np.pi * r[1:] ** 4 * P[1:] / (G_grav * m[1:] * Mtot * qcl * LN10)
    dX_dlnP = np.where(dXdlq == 0.0, 0.0, dXdlq * dlq_dlnP)
    # actual temperature gradient
    dlnPb_dlnP = np.sum(TempLaw.dlnPb_dX(X) * dX_dlnP, axis=0)
    nabla = wT / n_env * (1.0 - dlnPb_dlnP)
    # Ledoux term
    B = -np.sum(th["dP_dX"] * dX_dlnP, axis=0) / (P * th["chi_T"])
    N2_thermo = g**2 * rho / P * th["chi_T"] / th["chi_rho"] * (th["nabla_ad"] - nabla + B)
    # N2 (a): from the model's own rho(r)
    spl = make_interp_spline(r, np.log(rho), k=5)
    dlnrho_dr = spl(r, 1)
    N2a = -g * (dlnrho_dr + g / cs2)
    N2a_raw = N2a.copy()
    inner = r < r_center_thermo * R
    N2 = np.where(inner, N2_thermo, N2a)
    # ---- exterior mass (accurate q near the surface)
    def rho_fun(rr):
        return np.exp(spl(rr))
    mext = _exterior_mass(r, rho_fun, m)
    Mmodel = m[-1]
    q_ext = mext / Mmodel
    # moment of inertia on the grid (check of the ODE value)
    I_grid = _quad_grid(r, 8 * np.pi / 3 * rho * r**4)
    out = dict(r=r, m=m, rho=rho, P=P, T=T, g=g, cs2=cs2, Gamma1=th["Gamma1"], N2=N2, N2a_raw=N2a_raw,
               N2_thermo=N2_thermo, chiT=th["chi_T"], chirho=th["chi_rho"], nabla=nabla,
               nabla_ad=th["nabla_ad"], B_ledoux=B, XH=X[0], XHe=X[1], XC=X[2], XO=X[3],
               eta=th["eta"], Gamma_coul=th["Gamma_C"], Gamma_e=th["Gamma_e"], q=q_ext,
               q_struct=q_struct, cV=th["cV"], I_r=Iint, mext=mext)
    omega_dyn = np.sqrt(G_grav * Mmodel / R**3)
    out.update(dict(M=Mmodel, M_target=Mtot, R=R, Tc=Tc, I=res["I"], I_grid=I_grid, Pc=Pc,
                    rhoc=res["rhoc"], omega_dyn=omega_dyn, P_surf=res["P_surf"], T_surf=T_surf,
                    MHe_frac=MHe_frac if core == "CO" else 0.0, MH_frac=MH_frac or 0.0,
                    w_He=widths[0], w_H=widths[1], core=core, n_join=n_join, n_env=n_env,
                    coulomb=coulomb, rtol=rtol, r_center_thermo=r_center_thermo))
    if verbose:
        print("   done: R=%.6e cm (%.5f Rsun) rhoc=%.4e Pc=%.4e I/(MR^2)=%.5f  N=%d  (%.1fs)" %
              (R, R / Rsun, res["rhoc"], Pc, res["I"] / (Mmodel * R**2), r.size, time.time() - t0), flush=True)
    return out


def _quad_grid(r, f):
    spl = make_interp_spline(r, f, k=5)
    return float(spl.integrate(r[0], r[-1]))


def _eos_chunks(P, T, X, eos_kw, chunk=2000):
    keys = ("rho", "eta", "chi_rho", "chi_T", "cV", "Gamma1", "nabla_ad", "Gamma_C", "Gamma_e", "P", "E")
    out = {k: np.empty_like(P) for k in keys}
    out["dP_dX"] = np.empty((4,) + P.shape)
    eta_prev = None
    for i in range(0, P.size, chunk):
        sl = slice(i, i + chunk)
        rr = E.eos_PT(P[sl], T[sl], X[:, sl], comp_derivs=True, **eos_kw)
        for k in keys:
            out[k][sl] = rr[k]
        out["dP_dX"][:, sl] = rr["dP_dX"]
    return out


def _rho_chunks(P, T, X, eos_kw, chunk=3000):
    rho = np.empty_like(P)
    eta = np.empty_like(P)
    for i in range(0, P.size, chunk):
        sl = slice(i, i + chunk)
        rho[sl], eta[sl] = E.rho_PT(P[sl], T[sl], X[:, sl], **eos_kw)
    return rho, eta


# ============================================================ diagnostics
def region_masks(mod):
    """Named regions for the N^2 comparison (in log10 q of the exterior mass and r/R)."""
    r, R = mod["r"], mod["R"]
    lq = np.log10(np.clip(mod["q"], 1e-300, 1))
    x = r / R
    regs = {}
    rin = mod["r_center_thermo"]
    MHe, MH, wHe, wH = mod["MHe_frac"], mod["MH_frac"], mod["w_He"], mod["w_H"]
    lPs = np.log10(mod["P"] / mod["P_surf"])
    outer_ok = lPs > 2.0            # exclude the outermost 2 dex in pressure
    regs["centre (r<%.2fR)" % rin] = x < rin
    if MHe > 0:
        xHe = np.log10(MHe)
        regs["CO core"] = (x >= rin) & (lq > xHe + 3 * wHe)
        regs["C/He transition"] = np.abs(lq - xHe) <= 3 * wHe
        if MH > 0:
            xH = np.log10(MH)
            regs["He layer"] = (lq < xHe - 3 * wHe) & (lq > xH + 3 * wH)
    else:
        xH = np.log10(MH)
        regs["He core"] = (x >= rin) & (lq > xH + 3 * wH)
    if MH > 0:
        regs["He/H transition"] = np.abs(lq - xH) <= 3 * wH
        regs["H envelope"] = (lq < xH - 3 * wH) & outer_ok
    regs["outer 2 dex in P"] = ~outer_ok
    return regs


def report(mod, verbose=True):
    """Diagnostics dictionary + printed summary."""
    r, R, M = mod["r"], mod["R"], mod["M"]
    wdyn2 = G_grav * M / R**3
    N2a, N2b = mod["N2a_raw"], mod["N2_thermo"]
    lq = np.log10(np.clip(mod["q"], 1e-300, 1))
    d = {}
    d["R_cm"], d["R_Rsun"] = R, R / Rsun
    d["rhoc"], d["Pc"] = mod["rhoc"], mod["Pc"]
    d["I_over_MR2"] = mod["I"] / (M * R**2)
    d["I_grid_rel"] = mod["I_grid"] / mod["I"] - 1
    d["M_rel_err"] = M / mod["M_target"] - 1
    d["Npts"] = r.size
    d["N2_min_over_wdyn2"] = np.min(mod["N2"][1:]) / wdyn2
    d["N2_min_loc_rR"] = r[1:][np.argmin(mod["N2"][1:])] / R
    regs = region_masks(mod)
    d["regions"] = {}
    for name, mk in regs.items():
        if mk.sum() < 2:
            continue
        den = np.max(np.abs(N2b[mk]))
        diff = np.max(np.abs(N2a[mk] - N2b[mk])) / den
        N = np.sqrt(np.clip(mod["N2"][mk], 0, None)) / np.sqrt(wdyn2)
        d["regions"][name] = dict(npts=int(mk.sum()), maxrel=diff, Nmax=N.max(), Nmed=np.median(N),
                                  rR=(r[mk].min() / R, r[mk].max() / R))
    trans = []
    for lab, frac, w in (("C/He", mod["MHe_frac"], mod["w_He"]), ("He/H", mod["MH_frac"], mod["w_H"])):
        if frac and frac > 0:
            x0 = np.log10(frac)
            i0 = np.argmin(np.abs(lq - x0))
            win = np.abs(lq - x0) <= w
            # N2 spike: maximum within +-3 widths
            win3 = np.abs(lq - x0) <= 3 * w
            j = np.nonzero(win3)[0][np.argmax(mod["N2"][win3])]
            trans.append(dict(name=lab, logq_centre=x0, rR=r[i0] / R, npts_pm_w=int(win.sum()),
                              npts_pm_3w=int(win3.sum()),
                              N_spike_over_wdyn=np.sqrt(mod["N2"][j] / wdyn2), rR_spike=r[j] / R,
                              logq_spike=lq[j], T=mod["T"][i0], rho=mod["rho"][i0], eta=mod["eta"][i0]))
    d["transitions"] = trans
    if verbose:
        print("  R = %.5e cm = %.6f Rsun, M/Mt-1 = %.1e, rhoc = %.4e, Pc = %.4e, I/(MR^2) = %.5f (grid %.1e), N=%d" %
              (R, R / Rsun, d["M_rel_err"], d["rhoc"], d["Pc"], d["I_over_MR2"], d["I_grid_rel"], r.size))
        print("  min N2/wdyn^2 = %.3e at r/R = %.4f" % (d["N2_min_over_wdyn2"], d["N2_min_loc_rR"]))
        for name, v in d["regions"].items():
            print("   %-22s n=%6d r/R=[%.4f,%.6f] max|N2a-N2b|/max|N2b|=%.2e  N/wdyn: max=%.3f median=%.3f" %
                  (name, v["npts"], v["rR"][0], v["rR"][1], v["maxrel"], v["Nmax"], v["Nmed"]))
        for t in d["transitions"]:
            print("   transition %s: log q=%.2f at r/R=%.6f (T=%.3e rho=%.3e eta=%.1f); pts within +-w: %d, +-3w: %d;"
                  " N spike/wdyn=%.3f at r/R=%.6f, log q=%.3f" %
                  (t["name"], t["logq_centre"], t["rR"], t["T"], t["rho"], t["eta"], t["npts_pm_w"], t["npts_pm_3w"],
                   t["N_spike_over_wdyn"], t["rR_spike"], t["logq_spike"]))
    return d


SAVE_KEYS = ("r", "m", "rho", "P", "T", "g", "cs2", "Gamma1", "N2", "N2_thermo", "chiT", "chirho",
             "nabla", "nabla_ad", "XH", "XHe", "XC", "XO", "eta", "Gamma_coul",
             "q", "q_struct", "N2a_raw", "B_ledoux", "cV", "Gamma_e")
SAVE_SCALARS = ("M", "R", "Tc", "I", "Pc", "rhoc", "omega_dyn", "M_target", "P_surf", "T_surf",
                "MHe_frac", "MH_frac", "w_He", "w_H", "n_join", "n_env", "r_center_thermo", "rtol")


def save_model(mod, fname):
    d = {k: mod[k] for k in SAVE_KEYS}
    for k in SAVE_SCALARS:
        d[k] = np.float64(mod[k])
    d["core"] = np.array(mod["core"])
    d["coulomb"] = np.array(bool(mod["coulomb"]))
    np.savez(fname, **d)
