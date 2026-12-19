import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from figstyle import *
from peaks import powerfit
# ---------- Sub-question 3: new-term fraction
fig,ax=plt.subplots(1,2,figsize=(12,4.4))
def gmrow(A,s):
    a=np.abs(A[s]); a=a[(a>0)&np.isfinite(a)]; return np.exp(np.mean(np.log(a))) if len(a) else np.nan
out3={}
for br,lab,c in [('pro_k0','prograde k=0',C[0]),('ret_k0','retrograde k=0',C[1]),('ret_r','retrograde r-wave (k=−2)',C[2])]:
    d=pickle.load(open('../out/map_w002_%s.pkl'%br,'rb')); om=d['om']; q=d['q']
    s=(om>=0.005)&(om<=0.08)
    rat=[];rB=[];rC=[]
    for i in range(len(q)):
        ok=s&(np.abs(d['F'][i])>0)&(np.abs(d['Fstd'][i])>0)
        rat.append(gmrow(d['F'][i],ok)/gmrow(d['Fstd'][i],ok))
        rB.append(gmrow(d['FnoB'][i],ok)/gmrow(d['F'][i],ok)); rC.append(gmrow(d['FnoC'][i],ok)/gmrow(d['F'][i],ok))
    rat=np.array(rat); out3[br]=dict(q=q,ratio=rat,noB=np.array(rB),noC=np.array(rC))
    ax[0].loglog(q,rat,color=c,label=lab)
    if br=='ret_k0':
        ax[1].loglog(q,rB,color=C[1],label='retro k=0: drop radial new term (m q h)')
        ax[1].loglog(q,rC,color=C[1],ls='--',label='retro k=0: drop continuity new term (g)')
    if br=='pro_k0':
        ax[1].loglog(q,rB,color=C[0],label='prograde: drop m q h term')
        ax[1].loglog(q,rC,color=C[0],ls='--',label='prograde: drop g term')
for a in ax: a.axhline(1,color='#999999',lw=1)
ax[0].axhspan(0.5,2,color='#e6e6e6',zorder=0)
ax[0].set_xlabel('q'); ax[0].set_ylabel('F$_{full}$ / F$_{no\\ new\\ terms}$ (geo-mean over 0.005<ω̂<0.08)')
ax[0].set_title('Sub-question 3: effect of the Coriolis-on-equilibrium-tide terms'); ax[0].legend(fontsize=8)
ax[1].set_xlabel('q'); ax[1].set_ylabel('F with one new term removed / F$_{full}$'); ax[1].legend(fontsize=7.5)
ax[1].set_title('Dropping only one new term: the two nearly cancel')
plt.tight_layout(); plt.savefig('../figs/fig5_newterms.png')
pickle.dump(out3,open('../out/subq3.pkl','wb'))
for br,v in out3.items():
    q=v['q']; r=v['ratio']
    bad=np.where((r>2)|(r<0.5))[0]
    print(br,'first q with factor>2 difference: %.2f'%(q[bad[0]] if len(bad) else np.nan),' ratios at q=1,2,3,5,10,20:',['%.3g'%r[np.argmin(abs(q-x))] for x in [1,2,3,5,10,20]])
