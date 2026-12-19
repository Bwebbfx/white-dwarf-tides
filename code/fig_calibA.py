import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from figstyle import *
B=pickle.load(open('../out/hough_log.pkl','rb'))
lab={'pro_k0':'prograde k=0 (Kelvin)','ret_k0':'retrograde k=0 (gravito-inertial)','ret_k2':'retrograde k=2','ret_r':'retrograde k=-2 (r-wave)'}
col={'pro_k0':C[0],'ret_k0':C[1],'ret_k2':C[3],'ret_r':C[2]}
fig,ax=plt.subplots(1,3,figsize=(14,4.3))
for k in ['pro_k0','ret_k0','ret_k2','ret_r']:
    b=B[k]; s=(b['q']>0)&(b['q']<=(20 if k=='ret_k2' else 50))
    if k=='ret_r': s=s&(b['q']>=6.0)
    q=b['q'][s]
    ax[0].loglog(q,np.abs(b['lam'][s]),color=col[k],label=lab[k])
    ax[1].loglog(q,np.abs(b['h'][s]),color=col[k])
    ax[2].loglog(q,np.abs(b['g'][s]),color=col[k])
qq=np.logspace(0.5,1.7,10)
ax[0].loglog(qq,9*qq**2,'k:',lw=1); ax[0].text(25,1.6e3,'$9q^2$',fontsize=9)
ax[0].axhline(4,color='k',ls=':',lw=1); ax[0].text(15,5.5,'$m^2=4$',fontsize=9)
ax[0].axhline(4/9,color='k',ls=':',lw=1); ax[0].text(15,0.6,'$m^2/9$',fontsize=9)
ax[0].set_xlabel('q = 2Ω$_s$/ω'); ax[0].set_ylabel('|λ$_k$|'); ax[0].set_title('Hough eigenvalues (m = ±2, symmetric)')
ax[0].legend(fontsize=8,loc='upper left')
ax[1].set_xlabel('q'); ax[1].set_ylabel('|h$_{k2m}$|'); ax[1].set_title('Overlap with $Y_{2m}$')
ax[2].set_xlabel('q'); ax[2].set_ylabel('|g$_{k2m}$|'); ax[2].set_title('New Coriolis overlap $g_{k2m}$ (zero at q=0)')
ax[1].set_ylim(1e-3,1.5)
plt.tight_layout(); plt.savefig('../figs/fig1_hough.png')
# r-branch near zero crossing, linear
b=B['ret_r']; print('r-branch lambda at q=6.0: interpolated zero crossing',np.interp(0,b['lam'],b['q']))
