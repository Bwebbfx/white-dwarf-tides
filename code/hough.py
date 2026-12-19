"""
Hough functions of the Laplace tidal equation (traditional approximation).

Convention (re-derived, see report):
  perturbations ~ exp(i m phi - i omega t), omega > 0, q = 2 Omega_s / omega >= 0,
  m > 0 : prograde pattern (Omega_orb > Omega_s),  m < 0 : retrograde (super-synchronous).
  LTE:  d/dmu[(1-mu^2)/(1-q^2 mu^2) dH/dmu] - m^2 H/((1-mu^2)(1-q^2 mu^2))
        + q m (1+q^2 mu^2)/(1-q^2 mu^2)^2 H = -lambda H

Spectral method: horizontal displacement xi_h = grad S + rhat x grad T (unit sphere,
omega = 1), with S = sum s_l Y_l^m, T = sum t_l Y_l^m (t_l = i tau_l), and the
pressure-like potential W = sum w_l Y_l^m.  The TAR momentum equation
    -xi_h - i q cos(theta) rhat x xi_h = -grad W
projected on divergence / radial curl, plus continuity  div xi_h = -lambda W,
gives a real linear pencil (A0 + lambda A1) x = 0 for x = (w, tau).
Equatorially symmetric functions: w has l-|m| even, tau has l-|m| odd.

Overlap integrals (per unit normalised H_k, oint |H_k|^2 dA = 1):
  h_k  = oint Y_2m H_k^* dA  = w_2
  g_k  = oint div[ T^{-1}( i q sin(theta) Y_2m phi_hat ) ] H_k^* dA
       = q m s_2 - 4 q Q_3 tau_3      (adjoint / principal-value form, see notes)
  where T is the TAR horizontal operator above.  g_k multiplies xi_r^eq in the
  continuity equation; it comes from the non-traditional (sin theta) part of the
  Coriolis force acting on the equilibrium tide.  It vanishes at q = 0.
"""
import numpy as np
from scipy.linalg import eig
from scipy.special import lpmv, gammaln


def Qcoef(l, m):
    l = np.asarray(l, float)
    return np.sqrt(np.maximum(l * l - m * m, 0.0) / (4 * l * l - 1))


def pencil(q, m, N):
    am = abs(m)
    lw = am + 2 * np.arange(N)          # l of w (and s)
    lt = am + 1 + 2 * np.arange(N)      # l of tau
    Lw = lw * (lw + 1.0)
    Lt = lt * (lt + 1.0)
    # C: div row l(w-index i) <- tau at l-1 (index i-1) and l+1 (index i)
    C = np.zeros((N, N))
    D = np.zeros((N, N))
    for i, l in enumerate(lw):
        # tau_{l-1} is lt[i-1] (= l-1), tau_{l+1} is lt[i]
        if i - 1 >= 0:
            C[i, i - 1] = (l * l - 1) * Qcoef(l, m)
        C[i, i] = l * (l + 2) * Qcoef(l + 1, m)
    for j, l in enumerate(lt):
        # curl row l: s_{l-1} is lw[j], s_{l+1} is lw[j+1]
        D[j, j] = (l * l - 1) * Qcoef(l, m) / ((l - 1) * l)
        if j + 1 < N:
            D[j, j + 1] = l * (l + 2) * Qcoef(l + 1, m) / ((l + 1) * (l + 2))
    A0 = np.zeros((2 * N, 2 * N))
    A1 = np.zeros((2 * N, 2 * N))
    A0[:N, :N] = -np.diag(Lw)
    A0[:N, N:] = q * C
    A0[N:, N:] = np.diag(Lt + q * m)
    A1[:N, :N] = np.diag((Lw + q * m) / Lw)
    A1[N:, :N] = q * D
    return A0, A1, lw, lt


def eigen_all(q, m, N=120):
    """All finite eigenvalues lambda and eigenvectors (w, tau), w normalised."""
    A0, A1, lw, lt = pencil(q, m, N)
    vals, vecs = eig(A0, -A1)
    ok = np.isfinite(vals) & (np.abs(vals.imag) < 1e-6 * (1 + np.abs(vals.real)))
    lam = vals[ok].real
    V = vecs[:, ok].real
    w = V[:N]
    nrm = np.sqrt((w ** 2).sum(0))
    V = V / nrm
    order = np.argsort(lam)
    return lam[order], V[:, order], lw, lt


def overlaps(lam, vec, q, m, lw, lt):
    N = len(lw)
    w = vec[:N]
    tau = vec[N:]
    # fix sign so that h = w_2 >= 0 (phase of H is arbitrary)
    sgn = 1.0 if w[0] >= 0 else -1.0
    w = w * sgn
    tau = tau * sgn
    h = w[0]
    s2 = lam * w[0] / (lw[0] * (lw[0] + 1.0))
    Q3 = Qcoef(lw[0] + 1, m)
    g = q * m * s2 - 4.0 * q * Q3 * tau[0]
    return h, g, w, tau


def Ylm_mu(l, m, mu):
    """Orthonormal Y_l^m(theta, 0) as function of mu = cos theta (m may be <0)."""
    am = abs(m)
    norm = np.sqrt((2 * l + 1) / (4 * np.pi) * np.exp(gammaln(l - am + 1) - gammaln(l + am + 1)))
    P = lpmv(am, l, mu)
    y = norm * P
    if m < 0:
        y = y * (-1) ** am   # Y_l^{-m} = (-1)^m conj(Y_l^m); real at phi=0
    return y


def H_of_mu(w, lw, m, mu):
    return sum(wi * Ylm_mu(int(l), m, mu) for wi, l in zip(w, lw))


_YCACHE = {}


def Ymat(lw, m, n=4001):
    key = (int(lw[0]), len(lw), m, n)
    if key not in _YCACHE:
        mu = np.linspace(-0.999999, 0.999999, n)
        _YCACHE[key] = (mu, np.array([Ylm_mu(int(l), m, mu) for l in lw]))
    return _YCACHE[key]


def count_nodes(w, lw, m, n=4001):
    mu, Y = Ymat(lw, m, n)
    H = w @ Y
    s = np.sign(H)
    s = s[s != 0]
    return int(np.sum(s[1:] != s[:-1]))


class Branch:
    """Track one Hough branch in q by eigenvector continuity."""

    def __init__(self, m, N=160):
        self.m = m
        self.N = N

    def track(self, qs, lam_start, q_start=None):
        qs = np.asarray(qs)
        out = dict(q=[], lam=[], h=[], g=[], nodes=[], w=[], tau=[])
        prev = None
        for q in qs:
            lam, V, lw, lt = eigen_all(q, self.m, self.N)
            if prev is None:
                i = np.argmin(np.abs(lam - lam_start))
            else:
                # overlap with previous eigenvector (sign-insensitive), weighted by
                # closeness in lambda for robustness
                ov = np.abs(V.T @ prev)
                ov = ov / np.linalg.norm(V, axis=0) / np.linalg.norm(prev)
                i = np.argmax(ov)
            h, g, w, tau = overlaps(lam[i], V[:, i], q, self.m, lw, lt)
            out['q'].append(q); out['lam'].append(lam[i]); out['h'].append(h)
            out['g'].append(g); out['w'].append(w); out['tau'].append(tau)
            out['nodes'].append(count_nodes(w, lw, self.m))
            v = V[:, i].copy()
            prev = v if v[np.argmax(np.abs(v))] > 0 else -v
            self.lw, self.lt = lw, lt
        for k in ['q', 'lam', 'h', 'g', 'nodes']:
            out[k] = np.array(out[k])
        out['w'] = np.array(out['w']); out['tau'] = np.array(out['tau'])
        out['lw'] = self.lw
        return out


# ---------------------------------------------------------------- shooting check
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def shoot_mismatch(lam, q, m):
    """Non-singular first-order system in theta (pole -> equator), symmetric parity.
    dW/dth   = (1 - q^2 mu^2) xth + q m mu W / sin
    d(sin xth)/dth = sin * ( -lam W + m^2 W / sin^2 - q m mu xth / sin )
    Regular at pole: W ~ sin^|m|.  Symmetric: xth(pi/2) = 0.
    """
    am = abs(m)
    th0 = 1e-3

    def rhs(th, y):
        W, Z = y            # Z = sin(th) * xth
        s = np.sin(th); mu = np.cos(th)
        xth = Z / s
        dW = (1 - q * q * mu * mu) * xth + q * m * mu * W / s
        dZ = s * (-lam * W + m * m * W / s ** 2 - q * m * mu * xth / s)
        return [dW, dZ]
    # series at pole: W = th^am, and from dW eq: am th^(am-1) = xth + q m W/th
    # -> xth = m^2/(|m| + q m) th^(|m|-1)  (mu ~ 1)
    W0 = th0 ** am
    xth0 = m * m / (am + q * m) * th0 ** (am - 1)
    sol = solve_ivp(rhs, [th0, np.pi / 2], [W0, np.sin(th0) * xth0], rtol=1e-11, atol=1e-14,
                    method='DOP853')
    W, Z = sol.y[:, -1]
    return Z / np.sqrt(W * W + Z * Z)


def shoot_lambda(q, m, guess, frac=0.05):
    a, b = guess * (1 - frac), guess * (1 + frac)
    if guess < 0:
        a, b = b, a
    fa, fb = shoot_mismatch(a, q, m), shoot_mismatch(b, q, m)
    if fa * fb > 0:
        return np.nan
    return brentq(shoot_mismatch, a, b, args=(q, m), xtol=1e-12)
