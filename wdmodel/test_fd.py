import numpy as np, mpmath as mp, time
from eos import fd_integrals
mp.mp.dps = 30
def Fmp(k, eta, beta, which=0):
    eta = mp.mpf(eta); beta = mp.mpf(beta)
    def integ(x):
        s = mp.sqrt(1 + beta*x/2)
        f = 1/(mp.exp(x-eta)+1)
        if which == 0: return x**k * s * f
        if which == 1: return x**k * s * f*(1-f)
        return x**(k+1)/(4*s) * f
    pts = [0]
    e = float(eta)
    if e > 0:
        for d in (-40,-20,-10,-5,-2,0,2,5,10,20,40):
            if e+d > 0: pts.append(e+d)
    pts = sorted(set(pts)) + [mp.inf]
    return mp.quad(integ, pts)
cases = [(-30,1e-6),(-10,5e-6),(-2,1e-5),(0,1e-4),(1.5,1e-3),(5,2e-3),(20,1e-3),(39.9,1e-3),(40.1,1e-3),(45,1e-3),(100,1.7e-3),(240,1.7e-3),(1000,3.4e-4),(5000,1e-4),(3e4,1e-5),(50,0.05),(2,0.5)]
worst = 0
for eta, beta in cases:
    F, dFe, dFb = fd_integrals(np.array([eta]), np.array([beta]))
    for ik, k in enumerate((0.5,1.5,2.5)):
        for which, arr in enumerate((F, dFe, dFb)):
            ref = Fmp(k, eta, beta, which)
            rel = abs(arr[ik,0]/float(ref) - 1)
            worst = max(worst, rel)
            if rel > 1e-12: print("eta=%g beta=%g k=%g which=%d rel=%.2e" % (eta, beta, k, which, rel))
print("worst relative error vs mpmath (F, dF/deta, dF/dbeta; 17 (eta,beta) cases):", worst)
eta = np.random.uniform(-20, 2000, 2000); beta = np.full(2000, 1e-3)
t = time.time(); fd_integrals(eta, beta); print("vector 2000 pts: %.3f s" % (time.time()-t))
t = time.time()
for i in range(2000): fd_integrals(eta[i:i+1], beta[i:i+1])
print("scalar per call: %.1f us" % ((time.time()-t)/2000*1e6))
