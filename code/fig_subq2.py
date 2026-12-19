import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from figstyle import *
from scipy.interpolate import RegularGridInterpolator
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from tides import Model
D=pickle.load(open('../out/subq2_w002.pkl','rb')); om=D['om']; q=D['q']; g=D['res']['gm']
M=Model('../models/co06_hot_w002.npz')
div=LinearSegmentedColormap.from_list('div',['#0b3d7a','#257de0','#9cc3f0','#f2f2f2','#f9b48a','#f47230','#8a3208'])
def L(A): 
    with np.errstate(divide='ignore'): x=np.log10(A)
    return np.where(np.isfinite(x),x,-30)
lp=L(g['Fp']); lr=L(g['Fret']); ln=L(g['Fnr'])
Ip=RegularGridInterpolator((np.log10(q),np.log10(om)),lp,bounds_error=False,fill_value=np.nan)
Ir=RegularGridInterpolator((np.log10(q),np.log10(om)),lr,bounds_error=False,fill_value=np.nan)
In=lambda lo: np.interp(lo,np.log10(om),ln,left=np.nan,right=np.nan)
fig,ax=plt.subplots(1,3,figsize=(17,4.8))
# (a) ratio retro/pro at same (omega,q)
R=lr-lp; R[(lr<-29)|(lp<-29)]=np.nan
pc=ax[0].pcolormesh(np.log10(om),np.log10(q),np.clip(R,-6,3),cmap=div,norm=TwoSlopeNorm(0,-6,3),shading='nearest',rasterized=True)
ax[0].set_xlabel('log$_{10}$ ω̂'); ax[0].set_ylabel('log$_{10}$ q'); ax[0].set_title('log$_{10}$ F$_{retro}$/F$_{pro}$ at equal |ω| and Ω$_s$'); ax[0].grid(False)
fig.colorbar(pc,ax=ax[0],shrink=0.9)
# (b) (Porb, Ps/Porb) plane ratio to mirrored non-rotating
G=6.674e-8; Msun=1.989e33; Mc=0.6*Msun
Pm=np.logspace(np.log10(3),np.log10(300),260); X=np.linspace(0.3,2.5,260)
Z=np.full((len(X),len(Pm)),np.nan); Fabs=np.full_like(Z,np.nan)
for i,x in enumerate(X):
    for j,P in enumerate(Pm):
        Om=2*np.pi/(P*60); Oms=Om/x
        if abs(Oms-Om)<1e-12: continue
        omh=2*abs(Om-Oms)/M.wdyn; qq=Oms/abs(Om-Oms)
        if qq<0.01: qq=0.0101
        pt=np.array([np.log10(qq),np.log10(omh)])
        v=(Ip if Om>Oms else Ir)(pt)[0]
        n=In(np.log10(omh))
        if np.isfinite(v) and np.isfinite(n) and n>-29:
            Z[i,j]=max(v,-29)-n; Fabs[i,j]=v
pc2=ax[1].pcolormesh(Pm,X,np.clip(Z,-6,3),cmap=div,norm=TwoSlopeNorm(0,-6,3),shading='nearest',rasterized=True)
ax[1].contour(Pm,X,Z,levels=[-2],colors='k',linewidths=1.2)
ax[1].axhline(1,color='#666666',lw=1,ls=':'); ax[1].set_xscale('log')
ax[1].set_xlabel('P$_{orb}$ [min]'); ax[1].set_ylabel('P$_s$/P$_{orb}$  (<1: super-synchronous)')
ax[1].set_title('log$_{10}$ F(rotating) / F(non-rotating, same |ω|)\nblack: 10$^{-2}$ contour; white = outside computed (ω̂,q) range',fontsize=9.5); ax[1].grid(False)
fig.colorbar(pc2,ax=ax[1],shrink=0.9)
# (c) cut at fixed Porb across synchronization
for P,c in [(10,C[0]),(20,C[1]),(40,C[2])]:
    j=np.argmin(abs(Pm-P))
    ax[2].semilogy(X,10**Fabs[:,j],color=c,label='rotating, P$_{orb}$=%d min'%P)
    nn=[]
    for x in X:
        Om=2*np.pi/(P*60); Oms=Om/x; omh=2*abs(Om-Oms)/M.wdyn
        nn.append(10**In(np.log10(omh)) if omh>1e-3 else np.nan)
    ax[2].semilogy(X,nn,color=c,ls='--',lw=1.2,label='mirrored non-rotating')
ax[2].axvline(1,color='#666666',lw=1,ls=':'); ax[2].set_ylim(1e-22,1e-3)
ax[2].set_xlabel('P$_s$/P$_{orb}$'); ax[2].set_ylabel('|F| (geo-mean over ±0.05 dex in ω)'); ax[2].legend(fontsize=7,ncol=1)
ax[2].set_title('Cuts across synchronization (M = M′ = 0.6 M$_☉$)')
plt.tight_layout(); plt.savefig('../figs/fig6_asymmetry.png')
np.savez('../out/subq2_plane.npz',Pm=Pm,X=X,Z=Z,Fabs=Fabs)
# weak region extent statistics
for P in [5,10,20,40,60]:
    j=np.argmin(abs(Pm-P)); z=Z[:,j]; w=X[(z<-2)&(X<1)]
    print('Porb=%d min: weak (F_rot<1e-2 F_nonrot) super-sync range Ps/Porb in [%.2f, %.2f] (n=%d)'%(P,w.min() if len(w) else np.nan,w.max() if len(w) else np.nan,len(w)))
