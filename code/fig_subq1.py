import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from figstyle import *
from peaks import powerfit
A=pickle.load(open('../out/subq1_w002.pkl','rb')); B=pickle.load(open('../out/subq1_w002_outer.pkl','rb'))
def arr(rows,k): return np.array([r[k] for r in rows])
q=arr(A,'q'); lam=arr(A,'lam'); h=np.abs(arr(A,'h'))
an=h**2*lam**-2.5
s=q>=6
fits={}
for name,rows,key in [('full TAR, all forcing','A','Fmax'),('full TAR, standard forcing only','A','Fstd_max'),('forcing only above 0.6R (C/He jump), standard','B','Fstd_max'),('forcing only above 0.6R, all forcing','B','Fmax')]:
    R=A if rows=='A' else B
    qq=arr(R,'q'); y=arr(R,key); ss=(qq>=6)&(y>0)
    p,dp,_=powerfit(qq[ss],y[ss]); fits[name]=(-p,dp)
pa,_,_=powerfit(q[s],an[s]); fits['analytic h^2 lam^-5/2 (Fuller 2012 eq.69 generalised)']=(-pa,0)
ph,_,_=powerfit(q[s],h[s]); pl,_,_=powerfit(q[s],lam[s])
for k,v in fits.items(): print('p = %.2f +- %.2f   %s'%(v[0],v[1],k))
print('h ~ q^%.2f, lambda ~ q^%.2f over q=6-56'%(ph,pl))
fig,ax=plt.subplots(figsize=(7,4.6))
ax.loglog(q,arr(A,'Fmax'),'o-',color=C[1],label='TAR, all forcing terms (p=%.1f)'%fits['full TAR, all forcing'][0])
ax.loglog(q,arr(A,'Fstd_max'),'s-',color=C[0],label='TAR, no new terms (p=%.1f)'%fits['full TAR, standard forcing only'][0])
qb=arr(B,'q'); ax.loglog(qb,arr(B,'Fstd_max'),'^-',color=C[2],label='forcing only above 0.6R, no new terms (p=%.1f)'%fits['forcing only above 0.6R (C/He jump), standard'][0])
i6=np.argmin(abs(qb-6)); norm=arr(B,'Fstd_max')[i6]/an[np.argmin(abs(q-6))]
ax.loglog(q,an*norm,'k--',label='analytic: h$^2$ λ$^{-5/2}$ (p=%.1f), scaled at q=6'%fits['analytic h^2 lam^-5/2 (Fuller 2012 eq.69 generalised)'][0])
ax.axvspan(1,6,color='#f2f2f2',zorder=0)
ax.set_xlabel('q'); ax.set_ylabel('max F over 0.02 < ω̂ < 0.06 (peaks refined)')
ax.set_title('Sub-question 1: retrograde k=0 g-wave envelope vs q'); ax.legend(fontsize=7.5,loc='lower left')
plt.tight_layout(); plt.savefig('../figs/fig4_largeq.png')
pickle.dump(fits,open('../out/subq1_fits.pkl','wb'))
