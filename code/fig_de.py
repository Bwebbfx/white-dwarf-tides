import sys; sys.path.insert(0,'.')
import numpy as np
from figstyle import *
from tides import Model
fig,ax=plt.subplots(1,3,figsize=(16,4.5))
sets=[('../wdmodel/co06_hot.npz','co06_hot','tanh, w = 0.15 dex',C[1]),('../models/co06_hot_w002.npz','co06_hot_w002','tanh, w = 0.02 dex (baseline)',C[0]),('../models/co06_hot_de.npz','co06_hot_de','diffusive equilibrium',C[2])]
for p,t,lab,c in sets:
    d=np.load(p); lq=np.log10(np.maximum(d['q'],1e-20))
    ax[0].plot(lq,d['XHe'],color=c,label=lab); ax[0].plot(lq,d['XH'],color=c,ls='--',lw=1.3)
    M=Model(p); ax[1].semilogy(M.r,np.sqrt(np.maximum(M.N2,1e-30)),color=c,label=lab)
    nr=np.load('../out/nonrot_%s.npz'%t); s=nr['om']<=0.1
    ax[2].loglog(nr['om'][s],np.abs(nr['F0.99'][s]),color=c,lw=0.7,label=lab)
o=np.logspace(np.log10(0.003),-1,40); ax[2].loglog(o,20*o**5,'k--',lw=1.4,label='Fuller & Lai 2012: 20 ω̂$^5$')
ax[0].set_xlim(0,-6); ax[0].set_xlabel('log$_{10}$ q (mass above)'); ax[0].set_ylabel('X(He) solid, X(H) dashed'); ax[0].legend(fontsize=8,loc='center right'); ax[0].set_title('Composition, 0.6 M$_☉$ CO, T$_c$ = 10$^7$ K')
ax[1].set_xlim(0.6,1); ax[1].set_ylim(0.1,60); ax[1].set_xlabel('r/R'); ax[1].set_ylabel('N/(GM/R$^3$)$^{1/2}$'); ax[1].set_title('Brunt–Väisälä frequency')
ax[2].set_ylim(1e-22,1e-1); ax[2].set_xlabel('ω̂'); ax[2].set_ylabel('F (non-rotating)'); ax[2].legend(fontsize=7.5,loc='lower right'); ax[2].set_title('Non-rotating torque')
plt.tight_layout(); plt.savefig('../figs/fig7_de.png')
