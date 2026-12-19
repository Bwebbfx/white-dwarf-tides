"""Independent check of the structure integrator: zero-T Chandrasekhar WD (mu_e of the
50/50 C/O mix, no Coulomb, no ions) vs build_model with Tc=1e5 K, Coulomb off,
negligible He/H layers."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import eos as E, wd
mue = 1.0 / (0.5 * 6 / 12.0 + 0.5 * 8 / E.A_ion[3])
A0 = np.pi * E.m_e**4 * E.c_light**5 / (3 * E.h_planck**3)
B0 = 8 * np.pi / 3 * (E.m_e * E.c_light / E.h_planck)**3 * mue * E.m_u
Pfx = lambda x: A0 * (x * (2 * x * x - 3) * np.sqrt(1 + x * x) + 3 * np.arcsinh(x))
dPdx = lambda x: A0 * 8 * x**4 / np.sqrt(1 + x * x)
def model(xc):
    """integrate in x = p_F/(m_e c) (no inversion needed): dx/dr = -G m rho/(r^2 dP/dx)"""
    rhoc = B0 * xc**3
    r0 = 1e3; y0 = [4*np.pi/3*rhoc*r0**3, xc]
    def f(r, y):
        x = max(y[1], 0.0); rho = B0 * x**3
        return [4*np.pi*r*r*rho, -E.G_grav*y[0]*rho/(r**2*dPdx(max(x, 1e-30)))]
    ev = lambda r, y: y[1] - 1e-5 * xc; ev.terminal = True
    s = solve_ivp(f, (r0, 1e11), y0, method="DOP853", rtol=1e-11, atol=[1, 1e-16], events=ev)
    return s.y_events[0][0][0], s.t_events[0][0], rhoc
Mt = 0.6 * E.Msun
xc = brentq(lambda xc: model(xc)[0] - Mt, 0.5, 2.0, xtol=1e-12)
M, R, rhoc = model(xc)
print("independent zero-T Chandrasekhar (mu_e=%.5f): M=%.4f R=%.6e cm (%.6f Rsun) rhoc=%.5e" % (mue, M/E.Msun, R, R/E.Rsun, rhoc))
mod = wd.build_model(M=0.6, Tc=1e5, core="CO", MHe_frac=1e-12, MH_frac=None, coulomb=False, radiation=False,
                     T_surf=3e4, verbose=False)
print("build_model Tc=1e5, no Coulomb, no layers:   R=%.6e cm (%.6f Rsun) rhoc=%.5e  dR/R=%.1e drhoc/rhoc=%.1e" %
      (mod["R"], mod["R"]/E.Rsun, mod["rhoc"], mod["R"]/R-1, mod["rhoc"]/rhoc-1))
# Coulomb effect for the cool CO model C configuration (bare C/O surfaces at T<~1e6 K are
# outside the validity of a fully ionised liquid-OCP EOS: total P can turn negative there)
for Tc in (2e6, 1e7):
    a = wd.build_model(M=0.6, Tc=Tc, core="CO", MHe_frac=1e-2, MH_frac=1e-4, coulomb=True, verbose=False)
    b = wd.build_model(M=0.6, Tc=Tc, core="CO", MHe_frac=1e-2, MH_frac=1e-4, coulomb=False, verbose=False)
    print("CO 0.6 Tc=%.0e (He 1e-2, H 1e-4): R(Coulomb)=%.5e  R(no Coulomb)=%.5e  ratio-1=%.4f; rhoc %.4e vs %.4e" %
          (Tc, a["R"], b["R"], a["R"]/b["R"]-1, a["rhoc"], b["rhoc"]))
