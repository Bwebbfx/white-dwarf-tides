import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from figstyle import *
from matplotlib.colors import LinearSegmentedColormap
tag=sys.argv[1] if len(sys.argv)>1 else 'w002'
cm=LinearSegmentedColormap.from_list('seq',['#f4f8fd','#9cc3f0','#257de0','#0b3d7a','#061c38'])
br=[('pro_k0','Prograde k=0 (Kelvin), Ω>Ω$_s$'),('ret_k0','Retrograde k=0 g-waves, Ω$_s$>Ω'),('ret_k2','Retrograde k=2 g-waves'),('ret_r','Retrograde k=−2 r-waves (q>6)')]
fig,axs=plt.subplots(1,4,figsize=(18,4.6),sharey=True)
for ax,(b,title) in zip(axs,br):
    try: d=pickle.load(open('../out/map_%s_%s.pkl'%(tag,b),'rb'))
    except FileNotFoundError: ax.set_title(title+' (missing)'); continue
    F=np.abs(d['F']); F[F<=0]=np.nan
    L=np.log10(F)
    pc=ax.pcolormesh(np.log10(d['om']),np.log10(d['q']),L,vmin=-16,vmax=-2,cmap=cm,shading='nearest',rasterized=True)
    x=np.linspace(-3,-1,50)
    for Nn,ls,lab in [(1.8,'-','2Ω$_s$ = N(C/He spike)'),(0.12,'--','2Ω$_s$ = N(core, r=R/2)')]:
        ax.plot(x,np.log10(Nn/10**x),color='#f47230',ls=ls,lw=1.3,label=lab)
    ax.plot(x,np.log10(0.6/10**x),color='#ec4647',ls=':',lw=1.3,label='Ω$_s$ = 0.3 Ω$_{dyn}$')
    ax.set_xlim(-3,-1); ax.set_ylim(-2,np.log10(20)); ax.set_title(title,fontsize=10); ax.set_xlabel('log$_{10}$ ω̂'); ax.grid(False)
axs[0].set_ylabel('log$_{10}$ q'); axs[0].legend(fontsize=7,loc='lower left',frameon=True)
cb=fig.colorbar(pc,ax=axs,shrink=0.85,pad=0.01); cb.set_label('log$_{10}$ |F(ω, q)|')
fig.savefig('../figs/fig3_maps_%s.png'%tag,bbox_inches='tight')
