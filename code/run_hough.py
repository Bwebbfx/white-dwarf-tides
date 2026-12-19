import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from hough import *
N=160
res={}
qs=np.round(np.arange(0,20.0001,0.02),4)
# prograde k=0, k=2 ; retrograde k=0, k=2
res['pro_k0']=Branch(2,N).track(qs,6.0)
res['pro_k2']=Branch(2,N).track(qs,20.0)
res['ret_k0']=Branch(-2,N).track(qs,6.0)
res['ret_k2']=Branch(-2,N).track(qs,20.0)
# r branch: locate at q=10 the small positive eigenvalue, track down and up
lam,V,lw,lt=eigen_all(10.0,-2,N)
lam_r=lam[(lam>0)&(lam<1)][0]
down=Branch(-2,N).track(np.round(np.arange(10.0,1.0,-0.02),4),lam_r)
up=Branch(-2,N).track(np.round(np.arange(10.0,20.0001,0.02),4),lam_r)
r={}
for k in ['q','lam','h','g','nodes']:
    r[k]=np.concatenate([down[k][::-1],up[k][1:]])
r['w']=np.concatenate([down['w'][::-1],up['w'][1:]]); r['lw']=down['lw']
res['ret_r']=r
pickle.dump(res,open('../out/hough_branches.pkl','wb'))
for k,v in res.items():
    i=[np.argmin(abs(v['q']-x)) for x in [0,1,2,5,6,10,20] if x>=v['q'].min()-1e-9]
    print(k)
    for j in i: print('   q=%5.2f lam=%12.5f h=%9.5f g=%10.5f nodes=%d'%(v['q'][j],v['lam'][j],v['h'][j],v['g'][j],v['nodes'][j]))
