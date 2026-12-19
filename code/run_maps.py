import sys, os, time, pickle
sys.path.insert(0, '.')
import numpy as np
from rotmap import run_map
path = sys.argv[1]; tag = sys.argv[2]
branches = sys.argv[3].split(',') if len(sys.argv) > 3 else ['pro_k0', 'ret_k0', 'ret_r', 'ret_k2']
nom = int(sys.argv[4]) if len(sys.argv) > 4 else 400
om = np.logspace(-3, -1, nom)
qs_all = np.logspace(-2, np.log10(20), 100)
for br in branches:
    qs = qs_all if br != 'ret_r' else np.logspace(np.log10(6.05), np.log10(20), 30)
    t = time.time()
    out = run_map(path, br, qs, om, nproc=2)
    pickle.dump(out, open('../out/map_%s_%s.pkl' % (tag, br), 'wb'))
    print(br, 'done %.0fs' % (time.time() - t), flush=True)
