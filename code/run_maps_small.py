import sys, os, time, pickle
sys.path.insert(0, '.')
import numpy as np
from rotmap import run_map
models = sys.argv[1].split(',')
om = np.logspace(-3, -1, 250)
for path in models:
    tag = os.path.basename(path).replace('.npz', '')
    for br in ['pro_k0', 'ret_k0', 'ret_r']:
        qs = np.logspace(-2, np.log10(20), 25) if br != 'ret_r' else np.logspace(np.log10(6.2), np.log10(20), 8)
        t = time.time()
        out = run_map(path, br, qs, om, nproc=2)
        pickle.dump(out, open('../out/smap_%s_%s.pkl' % (tag, br), 'wb'))
        print(tag, br, 'done %.0fs' % (time.time() - t), flush=True)
