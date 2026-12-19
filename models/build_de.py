import sys,time; sys.path.insert(0,'.')
import numpy as np
from diffeq import *
cases={'co06_hot_de':dict(M=0.6,Tc=1e7,core='CO',MHe_frac=1e-2,MH_frac=1e-4),
       'co06_warm_de':dict(M=0.6,Tc=4e6,core='CO',MHe_frac=1e-2,MH_frac=1e-4),
       'co06_cool_de':dict(M=0.6,Tc=2e6,core='CO',MHe_frac=1e-2,MH_frac=1e-4),
       'he03_de':dict(M=0.3,Tc=1e7,core='He',MHe_frac=None,MH_frac=1e-3)}
for name in (sys.argv[1:] or list(cases)):
    t=time.time(); print(name,flush=True)
    mod,prof,hist=build_de_model(n_iter=5,**cases[name])
    wd.save_model(mod,name+'.npz')
    print(name,'saved R=%.5e I=%.4f %.0fs'%(mod['R'],mod['I']/(mod['M']*mod['R']**2),time.time()-t),flush=True)
