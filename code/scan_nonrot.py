import sys,time; sys.path.insert(0,'.')
import numpy as np
from tides import *
name=sys.argv[1]; nom=int(sys.argv[2]) if len(sys.argv)>2 else 3000
M=Model(name if name.endswith('.npz') else '../wdmodel/%s.npz'%name); name=name.split('/')[-1].replace('.npz','')
om=np.logspace(np.log10(0.003),np.log10(0.15),nom)
t=time.time()
out={}
for ro in [0.97,0.99]:
    res=solve(M,om,6.0,2,np.tile([1,0,0],(nom,1)),r_out=ro,r_in=1e-3)
    out['F%.2f'%ro]=res['Fflux']; out['steps']=res['steps']
np.savez('../out/nonrot_%s.npz'%name,om=om,**out)
print(name,'time %.1fs'%(time.time()-t),'maxsteps',out['steps'].max())
F=out['F0.99']
# envelope: local maxima in log bins
for lo,hi in [(0.003,0.005),(0.005,0.01),(0.01,0.02),(0.02,0.04),(0.04,0.08),(0.08,0.15)]:
    s=(om>=lo)&(om<hi)
    i=np.argmax(F[s]); print('  [%g,%g] maxF=%.3e at %.4f  maxF/om^5=%.2f  minF=%.2e  frac_neg=%.2f'%(lo,hi,F[s][i],om[s][i],F[s][i]/om[s][i]**5,np.min(np.abs(F[s])),np.mean(F[s]<0)))
r=np.abs(np.log10(np.abs(out['F0.97'])/np.abs(out['F0.99'])))
print('  r_out 0.97 vs 0.99: median |dlog F| %.3f, 90pct %.3f'%(np.median(r),np.percentile(r,90)))
