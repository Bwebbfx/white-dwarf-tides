import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from tides import *
from rotmap import branch_funcs
path=sys.argv[1]; tag=sys.argv[2]
M=Model(path)
om=np.logspace(-3,-1,300)
bf=branch_funcs('ret_r')
out={}
for q in [7.0,10.0,20.0]:
    lam,h,g=bf(q); m=-2
    co=np.tile([h,m*q*h,g],(len(om),1))
    for rin in [1.2e-4,1e-3,1e-2,1e-1]:
        for root in [+1,-1,'rigid','free']:
            if root!=1 and rin not in (1e-3,1e-2): continue
            res=solve(M,om,lam,m,co,r_in=rin,root=root)
            out[(q,rin,root)]=res['Fflux']
    ref=out[(q,1e-3,1)]
    print('q=%.0f lam=%.4f alpha+=%.3f alpha-=%.3f'%(q,lam,frob_alpha(lam,1),frob_alpha(lam,-1)))
    for k,v in out.items():
        if k[0]!=q: continue
        ok=(np.abs(ref)>0)&(np.abs(v)>0); r=np.log10(np.abs(v[ok]/ref[ok])); s=om[ok]<0.08
        def env(F,lo,hi):
            w=(om>=lo)&(om<hi); return np.abs(F[w]).max()
        print('   rin=%.1e root=%5s  median|dlogF|=%.3f  max|dlogF|=%.3f  env[0.003,0.01] ratio=%.3f  env[0.01,0.03] ratio=%.3f env[0.03,0.08] ratio=%.3f'%(k[1],str(k[2]),np.median(np.abs(r[s])),np.max(np.abs(r[s])),env(v,0.003,0.01)/env(ref,0.003,0.01),env(v,0.01,0.03)/env(ref,0.01,0.03),env(v,0.03,0.08)/env(ref,0.03,0.08)),flush=True)
pickle.dump(dict(om=om,out=out),open('../out/rin_%s.pkl'%tag,'wb'))
