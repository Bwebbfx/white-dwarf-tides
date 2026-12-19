import sys; sys.path.insert(0,'.')
import numpy as np
from tides import *
from peaks import *
res_all={}
for tag,path in [('w015','../wdmodel/co06_hot.npz'),('w005','../models/co06_hot_w005.npz'),('w002','../models/co06_hot_w002.npz'),('w0005','../models/co06_hot_w0005.npz')]:
    M=Model(path)
    d=np.load('../out/nonrot_%s.npz'%('co06_hot' if tag=='w015' else 'co06_hot_'+tag)); om=d['om']; F=d['F0.99']
    func=lambda o: solve(M,o,6.0,2,np.tile([1,0,0],(len(o),1)))['Fflux']
    s=om<0.1
    op,Fp=refine_peaks(func,om[s],F[s])
    xs,ys=upper_envelope(op,Fp,nbins=10,lo=0.003,hi=0.045)
    p,dp,f=powerfit(xs,ys)
    # fixed slope 5 normalisation: median of Fp/om^5 over the top envelope points
    f5=np.median(ys/xs**5)
    print(tag,'npeaks',len(op),'envelope slope %.2f +- %.2f'%(p,dp),'f(slope5)=%.2f'%f5, ' env pts:',' '.join('%.4f:%.1e'%(a,b) for a,b in zip(xs,ys)),flush=True)
    res_all[tag]=dict(op=op,Fp=Fp,xs=xs,ys=ys,p=p,dp=dp,f5=f5)
    # decades of variation within small intervals
    for lo,hi in [(0.01,0.012),(0.03,0.036)]:
        q=(om>=lo)&(om<hi); print('   decades in [%g,%g]: %.1f'%(lo,hi,np.log10(np.abs(F[q]).max()/np.abs(F[q]).min())))
import pickle; pickle.dump(res_all,open('../out/calibB_peaks.pkl','wb'))
