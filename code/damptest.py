"""Linear waves: reflecting surface (Lagrangian dP = 0 at 0.999R) with physical radiative damping
N^2 -> N^2 (1 - i K k_r^2/omega) vs outgoing waves at 0.99R."""
import sys, pickle; sys.path.insert(0, '.')
import numpy as np
from tides import *
from rotmap import branch_funcs
path = sys.argv[1]; tag = sys.argv[2]; Teff = float(sys.argv[3])
G = 6.674e-8; sig = 5.6704e-5; a_rad = 7.5657e-15; c = 2.9979e10
d = np.load(path); M = Model(path)
r = d['r']; R = float(d['R']); Mm = float(d['M']); T = d['T']; rho = d['rho']; P = d['P']
L = 4 * np.pi * R ** 2 * sig * Teff ** 4
kap = 16 * np.pi * a_rad * c * G * d['m'] * T ** 4 * np.maximum(d['nabla'], 1e-12) / (3 * L * P)
cP = d['cV'] * d['Gamma1'] / d['chirho']
K = 16 * sig * T ** 3 / (3 * kap * rho ** 2 * cP)
wd = np.sqrt(G * Mm / R ** 3)
x = r / R
sel = (x > 0.9) & (x < 0.99995)
khat = K[sel] / (R ** 2 * wd) * np.maximum(d['N2'][sel], 0) / wd ** 2 / x[sel] ** 2
set_damp_profile(x[sel], khat)

def Jexact(res, m):
    rr = res['rout']; s = rr < 0.96
    rh = np.array([M.bg(v)[6] for v in rr[s]])
    return (W22SQ * 2 * m * rr[s] ** 2 * rh * np.imag(np.conj(res['u'][0][s]) * res['xi'][0][s])).mean()

out = {}
for br, q, lo, hi in [('pro_k0', 0.01, 0.003, 0.03), ('ret_k0', 5.0, 0.003, 0.03), ('ret_r', 10.0, 0.003, 0.012)]:
    lam, h, g = branch_funcs(br)(q); m = 2 if br.startswith('pro') else -2
    co = [h, m * q * h, g]
    for wlo, whi in [(lo, lo * 1.6), (np.sqrt(lo * hi) / 1.25, np.sqrt(lo * hi) * 1.25), (hi / 1.6, hi)]:
        om = np.logspace(np.log10(wlo), np.log10(whi), 300)
        set_damp_profile(x[sel], khat)
        Fo = F_from_parts(solve(M, om, lam, m, np.tile(co, (len(om), 1)), r_out=0.99), co)
        rr = np.linspace(0.93, 0.955, 50)
        Fr = np.array([Jexact(solve(M, [o], lam, m, [co], r_out=0.999, bc='reflect', r_prof=rr), m) for o in om])
        # radiative optical depth to 0.999R for this lam, omega (WKB)
        sel2 = (x > 0.9) & (x < 0.999)
        tau = np.trapezoid((khat[(x[sel] < 0.999)] * lam / np.mean(om) ** 3) * np.sqrt(lam) * np.sqrt(np.maximum(d['N2'][sel2], 0)) / wd / (np.mean(om) * x[sel2]), x[sel2])
        a, b = np.abs(Fo), np.abs(Fr)
        out[(br, q, wlo)] = dict(om=om, Fo=Fo, Fr=Fr, tau=tau)
        print('%s q=%g [%.4f,%.4f] tau~%.2e  outgoing: mean=%.2e geo=%.2e | reflect+damping: mean=%.2e geo=%.2e  sign ok %.2f  ratio(mean)=%.2f' % (
            br, q, wlo, whi, tau, a.mean(), np.exp(np.mean(np.log(a[a > 0]))), np.abs(Fr.mean()), np.exp(np.mean(np.log(b[b > 0]))),
            np.mean(np.sign(Fr) == np.sign(m)), Fr.mean() / Fo.mean()), flush=True)
set_damp_profile()
pickle.dump(out, open('../out/damptest_%s.pkl' % tag, 'wb'))
