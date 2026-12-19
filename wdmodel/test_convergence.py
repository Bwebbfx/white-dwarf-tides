"""Convergence / variant checks for model A and code paths."""
import numpy as np, time
import wd
base = dict(M=0.6, Tc=1e7, core="CO", MHe_frac=1e-2, MH_frac=1e-4, verbose=False)
ref = wd.build_model(**base)
def cmp(lab, mod):
    R0, R1 = ref["R"], mod["R"]
    # compare N2 on the reference grid in r/R where both defined
    x0, x1 = ref["r"]/R0, mod["r"]/R1
    N2i = np.interp(x0, x1, mod["N2"]/mod["omega_dyn"]**2)
    N20 = ref["N2"]/ref["omega_dyn"]**2
    mk = (x0 > 0.02) & (x0 < 0.999)
    print("%-34s R=%.8e (dR/R=%+.1e) Pc=%.8e (%+.1e) I/MR2=%.6f max|dN2|/N2 (0.02<r/R<0.999)=%.1e" %
          (lab, R1, R1/R0-1, mod["Pc"], mod["Pc"]/ref["Pc"]-1, mod["I"]/(mod["M"]*R1**2), np.max(np.abs(N2i[mk]/N20[mk]-1))))
print("reference (rtol 1e-11, N=%d): R=%.8e Pc=%.8e" % (ref["r"].size, ref["R"], ref["Pc"]))
t = time.time(); m = wd.build_model(**base, rtol=1e-12); cmp("rtol=1e-12", m); print("   (%.0fs)" % (time.time()-t))
mm = (m["r"] > 0.02*m["R"])
print("   rtol=1e-12 max pointwise |N2a/N2b-1| (r>0.02R): %.1e" % np.max(np.abs(m["N2a_raw"][mm]/m["N2_thermo"][mm]-1)))
m = wd.build_model(**base, rtol=1e-10); cmp("rtol=1e-10", m)
m = wd.build_model(**base, Ncore=18000, Nenv=18000, Ntrans=7000)
mm = (m["r"] > 0.02*m["R"])
cmp("grid x2 (N=%d)" % m["r"].size, m)
print("   grid x2 max pointwise |N2a/N2b-1| (r>0.02R): %.1e" % np.max(np.abs(m["N2a_raw"][mm]/m["N2_thermo"][mm]-1)))
m = wd.build_model(**base, coulomb=False); cmp("Coulomb OFF", m)
m = wd.build_model(**base, T_surf=1e4); cmp("T_surf=1e4", m)
m = wd.build_model(**base, n_join=8); cmp("n_join=8", m)
m = wd.build_model(**base, n_join=2); cmp("n_join=2", m)
m = wd.build_model(M=0.6, Tc=1e7, core="CO", MHe_frac=1e-2, MH_frac=None, verbose=False); cmp("no H layer (He surface)", m)
m = wd.build_model(M=0.6, Tc=1e7, core="CO", MHe_frac=1e-2, MH_frac=1e-4, widths=(0.3, 0.08), verbose=False); cmp("widths (0.3,0.08)", m)
d = wd.report(m, verbose=False)
for t_ in d["transitions"]:
    print("   widths (0.3,0.08): %s pts within +-w = %d" % (t_["name"], t_["npts_pm_w"]))
print("   min N2 (r>0): %.2e wdyn^2" % (m["N2"][1:].min()/m["omega_dyn"]**2))
