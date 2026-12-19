import sys; sys.path.insert(0,'.')
import numpy as np, pickle, time
from hough import *
def track(m,qs,lam_start,N):
    out=dict(q=[],lam=[],h=[],g=[],nodes=[])
    prev=None
    for j,q in enumerate(qs):
        lam,V,lw,lt=eigen_all(q,m,N)
        if prev is None: i=np.argmin(np.abs(lam-lam_start))
        else:
            ov=np.abs(V.T@prev)/np.linalg.norm(V,axis=0)
            i=np.argmax(ov)
        h,g,w,tau=overlaps(lam[i],V[:,i],q,m,lw,lt)
        # nodes with amplitude threshold
        nd=-1
        if j%40==0:
            mu,Y=Ymat(lw,m); H=w@Y; s=np.sign(H[np.abs(H)>1e-4*np.abs(H).max()]); nd=int(np.sum(s[1:]!=s[:-1]))
        for k,v in zip(['q','lam','h','g','nodes'],[q,lam[i],h,g,nd]): out[k].append(v)
        v=V[:,i]; prev=v/np.linalg.norm(v)
    return {k:np.array(v) for k,v in out.items()}
t=time.time()
N=200
qs=np.concatenate([[0.0],np.logspace(-2,2,1201)])
res={}
res['pro_k0']=track(2,qs,6.0,N); print('pro',time.time()-t,flush=True)
res['ret_k0']=track(-2,qs,6.0,N); print('ret',time.time()-t,flush=True)
res['ret_k2']=track(-2,qs,20.0,N); print('ret2',time.time()-t,flush=True)
# r-branch from q=10 both directions
lam,V,lw,lt=eigen_all(10.0,-2,N); lr=lam[(lam>0)&(lam<1)][0]
q1=qs[qs>=6.0]; q1=q1[q1<=10.0]; q2=qs[qs>=10.0]
qd=np.concatenate([q1[::-1]]); 
a=track(-2,np.concatenate([[10.0],q1[::-1]]),lr,N); b=track(-2,np.concatenate([[10.0],q2]),lr,N)
r={k:np.concatenate([a[k][1:][::-1],b[k][1:]]) for k in a}
res['ret_r']=r
pickle.dump(res,open('../out/hough_log.pkl','wb'))
print('done',time.time()-t)
for k,v in res.items():
    for qq in [1,6,10,20,50,100]:
        i=np.argmin(abs(v['q']-qq)); print(k,'q=%.2f lam=%.4f h=%.5f g=%.4f'%(v['q'][i],v['lam'][i],v['h'][i],v['g'][i]))
