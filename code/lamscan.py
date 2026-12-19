import sys,time; sys.path.insert(0,'.')
import numpy as np
from tides import *
path=sys.argv[1]; tag=sys.argv[2]
M=Model(path)
om=np.logspace(-3,-0.9,2500)
out={'om':om}
for lam in [2,6,20,60,200,600,2000,6000]:
    t=time.time()
    res=solve(M,om,lam,2,np.tile([1,0,0],(len(om),1)),r_out=0.99,r_in=1e-3)
    out['A%d'%lam]=F_from_parts(res,[1,0,0])
    out['B%d'%lam]=F_from_parts(res,[0,1,0])
    out['C%d'%lam]=F_from_parts(res,[0,0,1])
    print(lam,'%.1fs'%(time.time()-t),'steps max',res['steps'].max(),flush=True)
np.savez('../out/lamscan_%s.npz'%tag,**out)
