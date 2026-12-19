"""
Thermodynamically consistent, fully ionised EOS for white-dwarf interiors (cgs).

Components (all derived from free energies / one distribution function each):
  * electrons : ideal Fermi-Dirac gas, arbitrary degeneracy and special relativity
                (no pairs). n_e, P_e, E_e from generalized Fermi-Dirac integrals
                F_k(eta,beta) = int_0^inf x^k sqrt(1+beta x/2)/(exp(x-eta)+1) dx,
                evaluated by fixed composite Gauss quadrature (see fd_integrals).
  * ions      : ideal Maxwell-Boltzmann gas.
  * Coulomb   : one-component-plasma liquid free energy of Potekhin & Chabrier (2000),
                linear mixing over species, Gamma_j = Z_j^{5/3} e^2/(a_e kT).
                Optional (coulomb=False switches it off).
  * radiation : P = aT^4/3, E = aT^4.

Primary internal variables are (eta, T, X): rho follows from n_e(eta,T) and Y_e.
Derivatives (chi_rho, chi_T, c_V, Gamma1, nabla_ad, composition derivatives) are
analytic, using the eta- and beta-derivatives of the F_k integrals computed with the
same quadrature nodes.  Composition vector X = (X_H, X_He, X_C, X_O).
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.laguerre import laggauss
from scipy.special import expit

# ---------------------------------------------------------------- constants (CODATA 2018)
c_light = 2.99792458e10
h_planck = 6.62607015e-27
k_B = 1.380649e-16
m_e = 9.1093837015e-28
m_u = 1.66053906660e-24
e_esu = 4.80320471e-10
G_grav = 6.67430e-8
sigma_sb = 5.670374419e-5
a_rad = 4.0 * sigma_sb / c_light
Msun = 1.98841e33        # = (GM)_sun nominal / G
Rsun = 6.957e10

mec2 = m_e * c_light**2
_lam3 = (m_e * c_light / h_planck) ** 3
K_n = 8.0 * np.pi * np.sqrt(2.0) * _lam3
K_P = 16.0 * np.pi * np.sqrt(2.0) / 3.0 * mec2 * _lam3
K_E = 8.0 * np.pi * np.sqrt(2.0) * mec2 * _lam3

# ---------------------------------------------------------------- species H, He4, C12, O16
SPECIES = ("H1", "He4", "C12", "O16")
Z_ion = np.array([1.0, 2.0, 6.0, 8.0])
A_ion = np.array([1.007825032, 4.002603254, 12.0, 15.994914620])   # atomic masses / m_u

# PC2000 OCP liquid fit
A1_c = -0.9052
A2_c = 0.6322
A3_c = -np.sqrt(3.0) / 2.0 - A1_c / np.sqrt(A2_c)

# ---------------------------------------------------------------- Fermi-Dirac quadrature
_D = 40.0      # half-width (in x = E/kT) of the Fermi-surface window
_K = 12        # number of sub-intervals across the window (in t = sqrt(x))
_N0, _NM, _NL = 48, 28, 32
_xi0, _w0 = leggauss(_N0)
_xim, _wm = leggauss(_NM)
_ul, _wl = laggauss(_NL)
_wl_eu = _wl * np.exp(_ul)


def _fd_nodes(eta):
    """Nodes x, sqrt(x) and weights for int_0^inf g(x) dx, adapted to eta.
    Segments: [0, t_a] and K pieces of [t_a, t_b] in t = sqrt(x) (dx = 2t dt; this
    removes the x^{1/2} branch point at x = 0), with t_a = sqrt(max(eta-D,0)),
    t_b = sqrt(max(eta,0)+D); then Gauss-Laguerre on [t_b^2, inf)."""
    eta = np.asarray(eta, dtype=float)
    ta = np.sqrt(np.maximum(eta - _D, 0.0))
    tb = np.sqrt(np.maximum(eta, 0.0) + _D)
    n = eta.shape[0]
    # segment 0
    t0 = 0.5 * ta[:, None] * (_xi0 + 1.0)
    W0 = ta[:, None] * _w0 * t0                   # (ta/2) w * 2t
    # window
    hh = (tb - ta) / _K
    st = ta[:, None] + hh[:, None] * np.arange(_K)
    tm = (st[:, :, None] + 0.5 * hh[:, None, None] * (_xim + 1.0)).reshape(n, -1)
    Wm = (hh[:, None, None] * np.broadcast_to(_wm, (n, _K, _NM))).reshape(n, -1) * tm
    # tail
    xt = tb[:, None] ** 2 + _ul
    Wt = np.broadcast_to(_wl_eu, (n, _NL))
    sx = np.concatenate([t0, tm, np.sqrt(xt)], axis=1)
    x = sx * sx
    x[:, -_NL:] = xt
    W = np.concatenate([W0, Wm, Wt], axis=1)
    return x, sx, W


def fd_integrals(eta, beta, deriv=True):
    """Generalized Fermi-Dirac integrals for k = 1/2, 3/2, 5/2.
    Returns F (3,N) and, if deriv, dF/deta (3,N) and dF/dbeta (3,N)."""
    eta = np.atleast_1d(np.asarray(eta, dtype=float))
    beta = np.broadcast_to(np.atleast_1d(np.asarray(beta, dtype=float)), eta.shape)
    x, sx, W = _fd_nodes(eta)
    s = np.sqrt(1.0 + 0.5 * beta[:, None] * x)
    f = expit(eta[:, None] - x)
    base = W * sx * f          # weight * x^{1/2} * f
    F = np.empty((3,) + eta.shape)
    g = base * s
    F[0] = g.sum(axis=1)
    g = g * x
    F[1] = g.sum(axis=1)
    g = g * x
    F[2] = g.sum(axis=1)
    if not deriv:
        return F
    dFe = np.empty_like(F)
    g = W * sx * s * f * expit(x - eta[:, None])   # f(1-f), 1-f computed directly
    dFe[0] = g.sum(axis=1)
    g = g * x
    dFe[1] = g.sum(axis=1)
    g = g * x
    dFe[2] = g.sum(axis=1)
    dFb = np.empty_like(F)
    g = base * x / (4.0 * s)        # x^{k+1} f /(4 s)
    dFb[0] = g.sum(axis=1)
    g = g * x
    dFb[1] = g.sum(axis=1)
    g = g * x
    dFb[2] = g.sum(axis=1)
    return F, dFe, dFb


# ---------------------------------------------------------------- electrons in (eta, T)
def electrons(eta, T, deriv=True):
    """Electron number density, pressure, kinetic energy density and their
    derivatives w.r.t. eta (at fixed T) and lnT (at fixed eta)."""
    eta = np.atleast_1d(np.asarray(eta, dtype=float))
    T = np.broadcast_to(np.atleast_1d(np.asarray(T, dtype=float)), eta.shape)
    beta = k_B * T / mec2
    if not deriv:
        F = fd_integrals(eta, beta, deriv=False)
    else:
        F, Fe, Fb = fd_integrals(eta, beta, deriv=True)
    b15, b25, b35 = beta**1.5, beta**2.5, beta**3.5
    out = {}
    out["n"] = K_n * (b15 * F[0] + b25 * F[1])
    out["P"] = K_P * (b25 * F[1] + 0.5 * b35 * F[2])
    out["E"] = K_E * (b25 * F[1] + b35 * F[2])
    if deriv:
        b45 = beta**4.5
        out["n_eta"] = K_n * (b15 * Fe[0] + b25 * Fe[1])
        out["P_eta"] = K_P * (b25 * Fe[1] + 0.5 * b35 * Fe[2])
        out["E_eta"] = K_E * (b25 * Fe[1] + b35 * Fe[2])
        out["n_lnT"] = K_n * (1.5 * b15 * F[0] + b25 * Fb[0] + 2.5 * b25 * F[1] + b35 * Fb[1])
        out["P_lnT"] = K_P * (2.5 * b25 * F[1] + b35 * Fb[1] + 1.75 * b35 * F[2] + 0.5 * b45 * Fb[2])
        out["E_lnT"] = K_E * (2.5 * b25 * F[1] + b35 * Fb[1] + 3.5 * b35 * F[2] + b45 * Fb[2])
    return out


def eta_guess_from_ne(ne, T):
    """Approximate eta for given n_e, T (nondegenerate / degenerate interpolation)."""
    ne = np.asarray(ne, float)
    T = np.asarray(T, float)
    lam = h_planck / np.sqrt(2 * np.pi * m_e * k_B * T)
    eta_nd = np.log(0.5 * ne * lam**3)
    pF = h_planck * (3.0 * ne / (8.0 * np.pi)) ** (1.0 / 3.0)
    xF = pF / (m_e * c_light)
    EF = mec2 * (np.sqrt(1.0 + xF * xF) - 1.0)
    eta_d = EF / (k_B * T)
    return np.where(eta_nd < 0.0, eta_nd, np.maximum(eta_d, eta_nd))


def solve_eta_ne(ne, T, eta0=None, tol=1e-14, maxit=200):
    """Solve n_e(eta, T) = ne for eta (vectorized Newton on ln n, globally convergent
    because ln n(eta) is increasing and concave)."""
    ne = np.atleast_1d(np.asarray(ne, float))
    T = np.broadcast_to(np.atleast_1d(np.asarray(T, float)), ne.shape)
    eta = eta_guess_from_ne(ne, T) if eta0 is None else np.array(np.broadcast_to(eta0, ne.shape), float)
    eta = np.minimum(eta, 1e7)
    lnt = np.log(ne)
    act = np.ones(ne.shape, bool)
    for it in range(maxit):
        idx = np.nonzero(act)[0]
        if idx.size == 0:
            break
        el = electrons(eta[idx], T[idx], deriv=True)
        g = np.log(el["n"]) - lnt[idx]
        dg = el["n_eta"] / el["n"]
        step = -g / dg
        step = np.clip(step, -50.0 - 0.5 * np.abs(eta[idx]), 50.0 + 0.5 * np.abs(eta[idx]))
        eta[idx] += step
        done = np.abs(step) < tol * np.maximum(1.0, np.abs(eta[idx]))
        act[idx[done]] = False
    else:
        raise RuntimeError("solve_eta_ne did not converge")
    return eta


# ---------------------------------------------------------------- composition helpers
def comp_arrays(X):
    """X shape (4,) or (4,N) -> Ye, sum X/A (ions per m_u), mu_e, mu."""
    X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[:, None]
    Ye = np.tensordot(Z_ion / A_ion, X, axes=1)
    Yi = np.tensordot(1.0 / A_ion, X, axes=1)
    return X, Ye, Yi


def mu_e_mu(X):
    X, Ye, Yi = comp_arrays(X)
    return 1.0 / Ye, 1.0 / (Ye + Yi)


# ---------------------------------------------------------------- Coulomb (PC2000)
def ocp_u(G):
    """u = Gamma df/dGamma (reduced internal energy per ion) and Gamma du/dGamma."""
    sG = np.sqrt(G)
    a = np.sqrt(A2_c + G)
    u = G * sG * (A1_c / a + A3_c / (1.0 + G))
    Gdu = 1.5 * u + G * G * sG * (-0.5 * A1_c / a**3 - A3_c / (1.0 + G) ** 2)
    return u, Gdu


def ocp_f(G):
    sG = np.sqrt(G)
    return A1_c * (np.sqrt(G * (A2_c + G)) - A2_c * np.log(np.sqrt(G / A2_c) + np.sqrt(1.0 + G / A2_c))) \
        + 2.0 * A3_c * (sG - np.arctan(sG))


# ---------------------------------------------------------------- full EOS at (eta, T, X)
def eos_eta_T(eta, T, X, coulomb=True, radiation=True, ions=True, comp_derivs=False):
    """Full EOS given electron degeneracy parameter eta, temperature T, composition X.
    Returns dict with rho, P, E (erg/g), chi_rho, chi_T, cV (erg/g/K), Gamma1,
    nabla_ad, Gamma_e, etc.  If comp_derivs, also dP_dX (4,N) at fixed rho, T."""
    eta = np.atleast_1d(np.asarray(eta, float))
    T = np.broadcast_to(np.atleast_1d(np.asarray(T, float)), eta.shape).astype(float)
    X, Ye, Yi = comp_arrays(X)
    X = np.broadcast_to(X, (4,) + eta.shape)
    Ye = np.broadcast_to(Ye, eta.shape)
    Yi = np.broadcast_to(Yi, eta.shape)
    el = electrons(eta, T, deriv=True)
    ne = el["n"]
    rho = ne * m_u / Ye
    kT = k_B * T
    # ---- electrons, derivatives at fixed n_e (= fixed rho)
    r_eta_lnT = -el["n_lnT"] / el["n_eta"]           # (d eta / d lnT)_n
    Pe = el["P"]
    dPe_dlnrho = ne * el["P_eta"] / el["n_eta"]
    dPe_dlnT = el["P_lnT"] + el["P_eta"] * r_eta_lnT
    Ee = el["E"]                                     # per volume
    dEe_dlnT = el["E_lnT"] + el["E_eta"] * r_eta_lnT
    dEe_dlnrho = ne * el["E_eta"] / el["n_eta"]
    P = Pe.copy()
    E = Ee.copy()
    dP_dlnrho = dPe_dlnrho.copy()
    dP_dlnT = dPe_dlnT.copy()
    dE_dlnT = dEe_dlnT.copy()          # per volume, fixed rho
    dE_dlnrho = dEe_dlnrho.copy()      # per volume, fixed T
    ni_tot = rho * Yi / m_u
    if ions:
        Pi = ni_tot * kT
        P += Pi
        E += 1.5 * Pi
        dP_dlnrho += Pi
        dP_dlnT += Pi
        dE_dlnT += 1.5 * Pi
        dE_dlnrho += 1.5 * Pi
    # Coulomb
    a_e = (3.0 / (4.0 * np.pi * ne)) ** (1.0 / 3.0)
    Gam_e = e_esu**2 / (a_e * kT)
    out = {}
    if coulomb:
        Ec = np.zeros_like(P)
        dEc_dlnT = np.zeros_like(P)
        dEc_dlnrho = np.zeros_like(P)
        Gj_list = []
        for j in range(4):
            Gj = Z_ion[j] ** (5.0 / 3.0) * Gam_e
            nj = rho * X[j] / (A_ion[j] * m_u)
            u, Gdu = ocp_u(Gj)
            Ec += nj * kT * u
            dEc_dlnT += nj * kT * (u - Gdu)            # Gamma ~ 1/T
            dEc_dlnrho += nj * kT * (u + Gdu / 3.0)    # Gamma ~ rho^(1/3), n_j ~ rho
            Gj_list.append((Gj, u, Gdu))
        P += Ec / 3.0
        E += Ec
        dP_dlnrho += dEc_dlnrho / 3.0
        dP_dlnT += dEc_dlnT / 3.0
        dE_dlnT += dEc_dlnT
        dE_dlnrho += dEc_dlnrho
        out["P_coul"] = Ec / 3.0
    if radiation:
        Pr = a_rad * T**4 / 3.0
        P += Pr
        E += 3.0 * Pr
        dP_dlnT += 4.0 * Pr
        dE_dlnT += 12.0 * Pr
    chi_rho = dP_dlnrho / P
    chi_T = dP_dlnT / P
    # per-mass energy e = E/rho: (de/dT)_rho = dE_dlnT/(rho T)
    cV = dE_dlnT / (rho * T)
    Gamma3m1 = chi_T * P / (rho * T * cV)
    Gamma1 = chi_rho + chi_T * Gamma3m1
    nabla_ad = Gamma3m1 / Gamma1
    out.update(dict(rho=rho, P=P, E=E / rho, eta=eta, T=T, ne=ne, Pe=Pe,
                    chi_rho=chi_rho, chi_T=chi_T, cV=cV, Gamma1=Gamma1, nabla_ad=nabla_ad,
                    Gamma3m1=Gamma3m1, Gamma_e=Gam_e, Gamma_C=6.0 ** (5.0 / 3.0) * Gam_e,
                    dP_dlnrho=dP_dlnrho, dP_dlnT=dP_dlnT,
                    dE_dlnrho_vol=dE_dlnrho, mu_e=1.0 / Ye, mu=1.0 / (Ye + Yi)))
    # (d ln P / d eta)_T,X  (rho varies with eta through n_e)
    out["dlnP_deta"] = (el["P_eta"] + (dP_dlnrho - dPe_dlnrho) * el["n_eta"] / ne) / P
    if comp_derivs:
        # (dP/dX_j)_{rho,T} treating X_j as independent (n_e ~ rho Ye, n_j ~ rho X_j/A_j)
        dPdX = np.zeros((4,) + eta.shape)
        dPe_dne = el["P_eta"] / el["n_eta"]
        for j in range(4):
            dne = rho * Z_ion[j] / (A_ion[j] * m_u)
            dPdX[j] = dPe_dne * dne
            if ions:
                dPdX[j] += rho * kT / (A_ion[j] * m_u)
        if coulomb:
            # P_c = (kT/3) sum_i n_i u(Gamma_i), Gamma_i ~ Ye^(1/3) at fixed rho
            S = np.zeros_like(P)
            for i in range(4):
                Gi, u, Gdu = Gj_list[i]
                S += rho * X[i] / (A_ion[i] * m_u) * Gdu
            for j in range(4):
                Gj, u, Gdu = Gj_list[j]
                dPdX[j] += kT / 3.0 * (rho / (A_ion[j] * m_u) * u + S * (Z_ion[j] / A_ion[j]) / (3.0 * Ye))
        out["dP_dX"] = dPdX
    return out


def eos_rhoT(rho, T, X, eta0=None, **kw):
    """Full EOS at (rho, T, X)."""
    rho = np.atleast_1d(np.asarray(rho, float))
    T = np.broadcast_to(np.atleast_1d(np.asarray(T, float)), rho.shape)
    Xa, Ye, Yi = comp_arrays(X)
    ne = rho * np.broadcast_to(Ye, rho.shape) / m_u
    eta = solve_eta_ne(ne, T, eta0=eta0)
    return eos_eta_T(eta, T, X, **kw)


def _P_eta_only(eta, T, X, coulomb=True, radiation=True, ions=True):
    """Fast path: total P and d lnP/d eta at fixed T, X (used in rho(P,T) inversion)."""
    el = electrons(eta, T, deriv=True)
    Xa, Ye, Yi = comp_arrays(X)
    ne = el["n"]
    rho = ne * m_u / Ye
    kT = k_B * T
    P = el["P"].copy()
    dP = el["P_eta"].copy()
    dlnn = el["n_eta"] / ne
    if ions:
        Pi = rho * Yi / m_u * kT
        P += Pi
        dP += Pi * dlnn
    if coulomb:
        a_e = (3.0 / (4.0 * np.pi * ne)) ** (1.0 / 3.0)
        Gam_e = e_esu**2 / (a_e * kT)
        for j in range(4):
            if np.all(Xa[j] == 0.0):
                continue
            Gj = Z_ion[j] ** (5.0 / 3.0) * Gam_e
            nj = rho * Xa[j] / (A_ion[j] * m_u)
            u, Gdu = ocp_u(Gj)
            P += nj * kT * u / 3.0
            dP += nj * kT * (u + Gdu / 3.0) / 3.0 * dlnn
    if radiation:
        P += a_rad * T**4 / 3.0
    return P, dP / P, rho


def eta_guess_from_PT(P, T, X):
    """Crude initial eta for a given total pressure (ideal gas / T=0 electrons)."""
    Xa, Ye, Yi = comp_arrays(X)
    P = np.asarray(P, float)
    T = np.asarray(T, float)
    # nondegenerate estimate
    ne_nd = P / (k_B * T) * Ye / (Ye + Yi)
    # T = 0 degenerate estimate: invert P_e(x) ~ via UR/NR interpolation
    A0 = np.pi * m_e**4 * c_light**5 / (3.0 * h_planck**3)
    y = P / A0
    # NR: y = 1.6 x^5 ; UR: y = 2 x^4  -> x approx
    x = np.maximum((y / 1.6) ** 0.2, (y / 2.0) ** 0.25)
    ne_d = 8.0 * np.pi / 3.0 * (m_e * c_light * x / h_planck) ** 3
    ne = np.maximum(ne_nd, ne_d)
    return eta_guess_from_ne(ne, T)


def solve_eta_PT(P, T, X, eta0=None, tol=1e-14, maxit=200, **kw):
    """Solve P_total(eta, T, X) = P for eta (vectorized safeguarded Newton on ln P)."""
    P = np.atleast_1d(np.asarray(P, float))
    T = np.broadcast_to(np.atleast_1d(np.asarray(T, float)), P.shape).astype(float)
    Xa = np.asarray(X, float)
    if Xa.ndim == 1:
        Xa = np.broadcast_to(Xa[:, None], (4,) + P.shape)
    if eta0 is None:
        eta = eta_guess_from_PT(P, T, Xa)
    else:
        eta = np.array(np.broadcast_to(eta0, P.shape), float)
    lnP = np.log(P)
    act = np.ones(P.shape, bool)
    lo = np.full(P.shape, -np.inf)
    hi = np.full(P.shape, np.inf)
    eta_good = eta.copy()
    for it in range(maxit):
        idx = np.nonzero(act)[0]
        if idx.size == 0:
            break
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            Pm, dlnP, _ = _P_eta_only(eta[idx], T[idx], Xa[:, idx], **kw)
            g = np.log(Pm) - lnP[idx]
        bad = ~(np.isfinite(g) & np.isfinite(dlnP) & (dlnP > 0))
        if np.any(bad):
            # unphysical trial point (e.g. P_total <= 0): retreat towards last good eta
            ib = idx[bad]
            eta[ib] = 0.5 * (eta[ib] + eta_good[ib]) if it < maxit - 1 else eta[ib]
            if np.all(bad):
                continue
            idx = idx[~bad]
            g, dlnP = g[~bad], dlnP[~bad]
        eta_good[idx] = eta[idx]
        # maintain bracket
        lo[idx] = np.where(g < 0, np.maximum(lo[idx], eta[idx]), lo[idx])
        hi[idx] = np.where(g > 0, np.minimum(hi[idx], eta[idx]), hi[idx])
        step = -g / dlnP
        lim = 50.0 + 0.5 * np.abs(eta[idx])
        step = np.clip(step, -lim, lim)
        new = eta[idx] + step
        bad = (new <= lo[idx]) | (new >= hi[idx])
        with np.errstate(invalid="ignore"):
            bis = 0.5 * (lo[idx] + hi[idx])
        okb = np.isfinite(bis)
        new = np.where(bad & okb, bis, new)
        step = new - eta[idx]
        eta[idx] = new
        done = (np.abs(step) < tol * np.maximum(1.0, np.abs(eta[idx]))) | (g == 0.0)
        act[idx[done]] = False
    else:
        raise RuntimeError("solve_eta_PT did not converge")
    return eta


def rho_PT(P, T, X, eta0=None, **kw):
    """Density (and eta) for given P, T, X."""
    eta = solve_eta_PT(P, T, X, eta0=eta0, **kw)
    _, _, rho = _P_eta_only(eta, np.broadcast_to(np.atleast_1d(T), eta.shape).astype(float),
                            np.asarray(X, float) if np.ndim(X) > 1 else np.asarray(X, float)[:, None], **kw)
    return rho, eta


def eos_PT(P, T, X, eta0=None, **kw):
    """Full EOS at (P, T, X)."""
    ekw = {k: v for k, v in kw.items() if k in ("coulomb", "radiation", "ions")}
    eta = solve_eta_PT(P, T, X, eta0=eta0, **ekw)
    return eos_eta_T(eta, T, X, **kw)
