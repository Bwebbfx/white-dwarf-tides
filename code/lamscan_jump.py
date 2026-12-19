import sys,time; sys.path.insert(0,'.')
import numpy as np
from tides import *
path=sys.argv[1]; tag=sys.argv[2]; rc=float(sys.argv[3])
M=Model(path)
om=np.logspace(-2.5,-1.1,1200)
set_forcing_window(rc,0.1)
out={'om':om}
for lam in [6,20,60,200,600,2000]:
    t=time.time()
    res=solve(M,om,lam,2,np.tile([1,0,0],(len(om),1)))
    for k,c in zip('ABC',[[1,0,0],[0,1,0],[0,0,1]]): out['%s%d'%(k,lam)]=F_from_parts(res,c)
    print(lam,'%.1fs'%(time.time()-t),flush=True)
np.savez('../out/lamscan_jump_%s.npz'%tag,**out)
