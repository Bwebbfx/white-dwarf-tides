"""Along each saved model: Coulomb pressure fraction, sanity of EOS derivatives, surface Gamma."""
import numpy as np, eos as E
for nm in ("co06_hot", "co06_warm", "co06_cool", "he03"):
    d = np.load(nm + ".npz")
    X = np.vstack([d["XH"], d["XHe"], d["XC"], d["XO"]])
    r = E.eos_PT(d["P"], d["T"], X)
    fc = r["P_coul"] / r["P"]
    print("%-10s P_coul/P: min %.4f (at r/R=%.3f), centre %.4f, surface %.2e | Gamma_e surface %.3f, Gamma_C centre %.1f |"
          " min chi_rho %.3f, min chi_T %.2e, min cV %.2e, Gamma1 range [%.4f, %.4f] | rho recompute rel.err %.1e" %
          (nm, fc.min(), d["r"][np.argmin(fc)]/d["R"], fc[0], fc[-1], d["Gamma_e"][-1], d["Gamma_coul"][0],
           r["chi_rho"].min(), r["chi_T"].min(), r["cV"].min(), r["Gamma1"].min(), r["Gamma1"].max(),
           np.max(np.abs(r["rho"]/d["rho"]-1))))
