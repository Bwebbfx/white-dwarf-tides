"""EOS tests: limits of Gamma1, Maxwell relation, analytic vs finite-difference derivatives,
rho(P,T) inversion round trip."""
import numpy as np
import eos as E
Xco = np.array([0., 0., 0.5, 0.5]); XH = np.array([1., 0, 0, 0]); XHe = np.array([0, 1., 0, 0])
np.set_printoptions(precision=6)
print("=== Gamma1 limits ===")
# nondegenerate ideal gas, all components ON except radiation tiny: low rho, moderate T
r = E.eos_rhoT(1e-6, 1e5, XH, coulomb=False, radiation=False)
print("ideal nondeg H, rho=1e-6 T=1e5 (no Coul/rad): Gamma1=%.12f eta=%.2f  (5/3=%.12f)" % (r['Gamma1'][0], r['eta'][0], 5/3))
r = E.eos_rhoT(1e-6, 1e5, XH)
print("  same with Coulomb+radiation: Gamma1=%.10f, Gamma_e=%.3e" % (r['Gamma1'][0], r['Gamma_e'][0]))
# electrons only
for rho, T, lab in [(1e3, 1e4, "NR degenerate (x_F~0.08)"), (1e1, 1e2, "NR very degenerate"),
                    (1e12, 1e6, "UR degenerate (x_F~80)"), (1e14, 1e6, "UR (x_F~370)")]:
    r = E.eos_rhoT(rho, T, Xco, coulomb=False, radiation=False, ions=False)
    xF = 1.0088e-2*(rho/2)**(1/3)
    print("electrons only %-28s rho=%.0e T=%.0e: eta=%.3e x_F=%.3g Gamma1=%.10f" % (lab, rho, T, r['eta'][0], xF, r['Gamma1'][0]))
print("  (expect 5/3=1.6667 NR, 4/3=1.3333 UR)")
# zero-T check of P_e against Chandrasekhar analytic
rho = 3e6; T = 1e3
r = E.eos_rhoT(rho, T, Xco, coulomb=False, radiation=False, ions=False)
ne = rho*0.5/E.m_u*(1/E.A_ion[2]*6*0.5*2/ (6/12*0.5*2) ) if False else r['ne'][0]
x = E.h_planck*(3*ne/(8*np.pi))**(1/3)/(E.m_e*E.c_light)
P0 = np.pi*E.m_e**4*E.c_light**5/(3*E.h_planck**3)*(x*(2*x*x-3)*np.sqrt(1+x*x)+3*np.arcsinh(x))
print("T->0 electron pressure vs Chandrasekhar formula (rho=3e6, T=1e3): rel diff %.2e (eta=%.0f; finite-T correction ~ (pi^2/eta^2)*..)" % (r['P'][0]/P0-1, r['eta'][0]))

print("\n=== Maxwell relation (de/drho)_T = [P - T(dP/dT)_rho]/rho^2, finite differences of P,E (full EOS) ===")
def tot(lr, lT, X, **kw):
    r = E.eos_rhoT(np.exp(lr), np.exp(lT), X, **kw); return r['P'][0], r['E'][0]
worst = 0
for rho, T, X in [(3e6, 1e7, Xco), (3e6, 2e6, Xco), (1e4, 1e7, XHe), (10.0, 5e6, XH), (1e-4, 3e4, XH), (1e2, 1e7, XHe), (1e8, 1e8, Xco), (1e5, 1e5, Xco)]:
    lr, lT = np.log(rho), np.log(T); h = 1e-3
    def d(fun, which):
        # 4th-order central difference
        vals = []
        for s in (-2, -1, 1, 2):
            vals.append(fun(lr + s*h, lT) if which == 0 else fun(lr, lT + s*h))
        return (vals[0] - 8*vals[1] + 8*vals[2] - vals[3])/(12*h)
    Pf = lambda a, b: tot(a, b, X)[0]
    Ef = lambda a, b: tot(a, b, X)[1]
    P, e = tot(lr, lT, X)
    de_dlnrho = d(Ef, 0); dP_dlnT = d(Pf, 1)
    lhs = de_dlnrho*rho            # rho^2 (de/drho)_T
    rhs = P - dP_dlnT
    rel = abs(lhs - rhs)/P
    worst = max(worst, rel)
    r = E.eos_rhoT(rho, T, X)
    # analytic vs FD derivatives
    chiT_fd = dP_dlnT/P; chir_fd = d(Pf, 0)/P; cV_fd = d(Ef, 1)/T
    print("rho=%.0e T=%.0e X=%s eta=%9.3f Gam_e=%.2e | Maxwell rel.err=%.1e | chiT an/fd-1=%.1e chirho %.1e cV %.1e | Gamma1=%.6f" %
          (rho, T, X, r['eta'][0], r['Gamma_e'][0], rel, r['chi_T'][0]/chiT_fd-1, r['chi_rho'][0]/chir_fd-1, r['cV'][0]/cV_fd-1, r['Gamma1'][0]))
print("worst Maxwell-relation residual / P:", worst)

print("\n=== rho(P,T,X) inversion round trip ===")
rhos = np.logspace(-6, 8, 15); Ts = np.full(15, 5e6)
for X in (Xco, XH):
    r = E.eos_rhoT(rhos, Ts, X)
    rho2, eta2 = E.rho_PT(r['P'], Ts, X)
    print("max |rho_inv/rho-1| =", np.max(np.abs(rho2/rhos-1)))

print("\n=== composition derivatives (dP/dX)_rho,T analytic vs FD ===")
X0 = np.array([0.3, 0.3, 0.2, 0.2]); rho, T = 1e5, 8e6
r = E.eos_rhoT(rho, T, X0, comp_derivs=True)
for j in range(4):
    dX = np.zeros(4); dX[j] = 1e-5
    Pp = E.eos_rhoT(rho, T, X0 + dX)['P'][0]; Pm = E.eos_rhoT(rho, T, X0 - dX)['P'][0]
    print(" j=%d analytic %.10e  FD %.10e  rel %.1e" % (j, r['dP_dX'][j, 0], (Pp-Pm)/2e-5, r['dP_dX'][j, 0]/((Pp-Pm)/2e-5)-1))
