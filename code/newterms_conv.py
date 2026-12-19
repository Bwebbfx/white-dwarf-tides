import sys; sys.path.insert(0,'.')
import numpy as np
from tides import *
from rotmap import branch_funcs
om=np.logspace(np.log10(0.02),np.log10(0.08),300)
Ms={'base':Model('../models/co06_hot_w002.npz'),'fine':Model('../models/co06_hot_w002_fine.npz')}
def gm(F):
    a=np.abs(F); a=a[a>0]; return np.exp(np.mean(np.log(a)))
for br,m in [('pro_k0',2),('ret_k0',-2)]:
    for q in [1.0,2.0,3.2,5.0,10.0,20.0]:
        lam,h,g=branch_funcs(br)(q)
        line='%s q=%5.1f'%(br,q)
        for name,rtol in [('base',1e-8),('base',1e-10),('fine',1e-8)]:
            r=solve(Ms[name],om,lam,m,np.tile([h,m*q*h,g],(len(om),1)),rtol=rtol)
            Ff=F_from_parts(r,[h,m*q*h,g]); Fs=F_from_parts(r,[h,0,0])
            line+='  | %s rtol=%.0e: gmF=%.3e ratio full/std=%.4g'%(name,rtol,gm(Ff),gm(Ff)/gm(Fs))
        print(line,flush=True)
