import sys, pickle; sys.path.insert(0,'.')
import numpy as np
from figstyle import *
A={}; B={}
for t in ['w002a','w002b']:
    try: A.update(pickle.load(open('../out/fullscan_%s.pkl'%t,'rb')))
    except Exception: pass
    try: B.update(pickle.load(open('../out/fullscan2_%s.pkl'%t,'rb')))
    except Exception: pass
nr=np.load('../out/nonrot_co06_hot_w002.npz')
mp=pickle.load(open('../out/map_w002_ret_k0.pkl','rb'))
def gm(a):
    a=np.abs(a); a=a[(a>0)&np.isfinite(a)]; return np.exp(np.mean(np.log(a))) if len(a) else np.nan
rows=[]
for key in sorted(B, key=lambda k:(k[1],k[0])):
    q,m=key; om=B[key]['om']; Ff=B[key]['Fout']; Ft=A[key]['Ftar'] if key in A else np.full_like(om,np.nan)
    Fn=np.interp(np.log(om),np.log(nr['om']),np.abs(nr['F0.99']))
    rows.append((q,m,gm(Ff),gm(Ft),gm(Fn),np.nanmean(np.abs(Ff)),np.nanmean(np.abs(Ft)),np.nanmean(Fn)))
    print('q=%5.2f m=%+d  gm: full=%.2e TAR=%.2e nonrot=%.2e | full/TAR=%.2e full/nonrot=%.2e TAR/nonrot=%.2e | mean: full/TAR=%.2e full/nonrot=%.2e'%(q,m,gm(Ff),gm(Ft),gm(Fn),gm(Ff)/gm(Ft),gm(Ff)/gm(Fn),gm(Ft)/gm(Fn),np.nanmean(np.abs(Ff))/np.nanmean(np.abs(Ft)),np.nanmean(np.abs(Ff))/np.nanmean(Fn)))
pickle.dump(rows,open('../out/full_summary.pkl','wb'))
fig,ax=plt.subplots(1,3,figsize=(17,4.6))
for i,(key,title) in enumerate([((5.0,-2),'Retrograde, q = 5 (TAR weak band)'),((10.0,-2),'Retrograde, q = 10 (r-waves below ω̂≈0.027)')]):
    if key not in B: continue
    om=B[key]['om']
    ax[i].loglog(om,np.abs(B[key]['Fout']),'o-',ms=3,color=C[1],lw=1.2,label='full Coriolis (this work)')
    if key in A: ax[i].loglog(om,np.abs(A[key]['Ftar']),'s-',ms=3,color=C[0],lw=1.2,label='traditional approx. (Fuller & Lai 2014)')
    ax[i].loglog(nr['om'],np.abs(nr['F0.99']),color='#999999',lw=0.6,label='non-rotating')
    ax[i].set_xlim(om.min(),om.max()); ax[i].set_xlabel('ω̂'); ax[i].set_ylabel('|F|'); ax[i].set_title(title); ax[i].legend(fontsize=8)
R=np.array(rows)
for mm,c,lab in [(2,C[0],'prograde'),(-2,C[1],'retrograde')]:
    s=R[:,1]==mm
    ax[2].semilogy(R[s,0],R[s,2]/R[s,3],'o-',color=c,label=lab+': full / TAR')
    ax[2].semilogy(R[s,0],R[s,2]/R[s,4],'s--',color=c,label=lab+': full / non-rotating')
ax[2].axhline(1,color='#999999',lw=1); ax[2].set_xscale('log'); ax[2].set_xlabel('q'); ax[2].set_ylabel('ratio of geometric-mean |F| over the window')
ax[2].set_title('Full Coriolis vs traditional approximation'); ax[2].legend(fontsize=7.5)
plt.tight_layout(); plt.savefig('../figs/fig8_fullcoriolis.png')
