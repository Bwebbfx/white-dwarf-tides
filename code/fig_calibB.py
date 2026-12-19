import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from figstyle import *
from tides import *
fig,ax=plt.subplots(1,3,figsize=(16,4.6))
tags=[('co06_hot','w = 0.15 dex (smooth)',C[1]),('co06_hot_w005','w = 0.05 dex',C[3]),('co06_hot_w002','w = 0.02 dex (baseline)',C[0]),('co06_hot_w0005','w = 0.005 dex',C[6])]
for t,l,c in tags:
    d=np.load('../out/nonrot_%s.npz'%t); om=d['om']; F=np.abs(d['F0.99']); s=om<=0.1
    ax[0].loglog(om[s],F[s],lw=0.7 if t!='co06_hot_w002' else 1.0,color=c,label=l,alpha=0.9)
om=np.logspace(np.log10(0.003),-1,50)
ax[0].loglog(om,20*om**5,'k--',lw=1.5,label='Fuller & Lai 2012 fit: 20 ω̂$^5$')
ax[0].set_ylim(1e-17,1e-1); ax[0].set_xlabel('ω̂ = ω/(GM/R$^3$)$^{1/2}$'); ax[0].set_ylabel('F(ω), non-rotating'); ax[0].legend(fontsize=7.5,loc='lower right')
ax[0].set_title('Calibration B: non-rotating torque, 0.6 M$_☉$ CO, T$_c$=10$^7$ K')
for t,l,c in tags:
    p='../wdmodel/co06_hot.npz' if t=='co06_hot' else '../models/%s.npz'%t
    M=Model(p); ax[1].semilogy(M.r,np.sqrt(np.maximum(M.N2,1e-30)),color=c,lw=1.2,label=l)
ax[1].set_xlim(0.7,1.0); ax[1].set_ylim(0.1,60); ax[1].set_xlabel('r/R'); ax[1].set_ylabel('N/(GM/R$^3$)$^{1/2}$'); ax[1].set_title('Brunt–Väisälä frequency (C/He at 0.84R, He/H at 0.92R)')
ax[1].legend(fontsize=7.5)
M=Model('../models/co06_hot_w002.npz')
rp=np.linspace(0.7,0.99,600)
for om,c in [(0.01,C[0]),(0.03,C[1]),(0.06,C[2])]:
    res=solve(M,[om],6.0,2,[[1,0,0]],r_prof=rp)
    rr,J=wave_flux_profile(M,res,om,6.0,2,(1,0,0))
    ax[2].plot(rr,J/res['Fflux'][0],color=c,lw=1.3,label='ω̂ = %.2f'%om)
ax[2].axvline(0.837,color='#999999',ls=':',lw=1); ax[2].text(0.815,2.6,'C/He',fontsize=8,color='#666666')
ax[2].axvline(0.922,color='#999999',ls=':',lw=1); ax[2].text(0.925,2.6,'He/H',fontsize=8,color='#666666')
ax[2].set_ylim(-3,3); ax[2].set_xlim(0.7,0.99); ax[2].set_xlabel('r/R'); ax[2].set_ylabel('J̇(r) / J̇(0.99R)')
ax[2].set_title('Wave angular-momentum flux (baseline model)'); ax[2].legend(fontsize=8,loc='lower left')
plt.tight_layout(); plt.savefig('../figs/fig2_calibB.png')
