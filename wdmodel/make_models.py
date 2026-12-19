"""Build and save the four WD models (A-D) and print diagnostics."""
import json, sys, time
import numpy as np
import wd

MODELS = {
    "co06_hot":  dict(M=0.6, Tc=1.0e7, core="CO", MHe_frac=1e-2, MH_frac=1e-4),
    "co06_warm": dict(M=0.6, Tc=4.0e6, core="CO", MHe_frac=1e-2, MH_frac=1e-4),
    "co06_cool": dict(M=0.6, Tc=2.0e6, core="CO", MHe_frac=1e-2, MH_frac=1e-4),
    "he03":      dict(M=0.3, Tc=1.0e7, core="He", MHe_frac=None, MH_frac=1e-3),
}

def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o

if __name__ == "__main__":
    names = sys.argv[1:] or list(MODELS)
    allrep = {}
    for name in names:
        t0 = time.time()
        mod = wd.build_model(**MODELS[name])
        wd.save_model(mod, "%s.npz" % name)
        print("== %s saved (%.1f s)" % (name, time.time() - t0))
        allrep[name] = _clean(wd.report(mod))
    try:
        old = json.load(open("diagnostics.json"))
    except Exception:
        old = {}
    old.update(allrep)
    json.dump(old, open("diagnostics.json", "w"), indent=1)
