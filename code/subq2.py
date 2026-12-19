"""Sub-question 2: prograde-retrograde asymmetry, weak-dissipation region."""
import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from scipy.interpolate import RegularGridInterpolator
from figstyle import *
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
tag=sys.argv[1] if len(sys.argv)>1 else 'w002'
pre=sys.argv[2] if len(sys.argv)>2 else 'map'
def load(b): return pickle.load(open('../out/%s_%s_%s.pkl'%(pre,tag,b),'rb'))
def smooth(F,om,half=0.05,kind='gm'):
    lo=np.log10(om); out=np.full(F.shape,np.nan)
    A=np.abs(F)
    for j in range(len(om)):
        s=np.abs(lo-lo[j])<=half
        sub=A[:,s]
        if kind=='gm':
            with np.errstate(divide='ignore'):
                L=np.log(np.where(sub>0,sub,np.nan))
            out[:,j]=np.exp(np.nanmean(L,axis=1))
            out[:,j][np.all(~(sub>0),axis=1)]=0
        else: out[:,j]=np.nanmax(sub,axis=1)
    return out
P=load('pro_k0'); om=P['om']; q=P['q']
R0=load('ret_k0')
try: R2=load('ret_k2')
except FileNotFoundError: R2=None
Rr=load('ret_r')
res={}
for kind in ['gm','max']:
    Fp=smooth(P['F'],om,kind=kind)
    Fr0=smooth(R0['F'],om,kind=kind); Fr2=smooth(R2['F'],om,kind=kind) if R2 is not None else 0*Fr0
    Frr_s=smooth(Rr['F'],om,kind=kind)
    # put r-branch on main q grid (0 for q<6.05)
    Frr=np.zeros_like(Fr0)
    for i,qq in enumerate(q):
        if qq>=Rr['q'][0]:
            k=np.argmin(np.abs(np.log(Rr['q'])-np.log(qq))); Frr[i]=np.nan_to_num(Frr_s[k])
    Fret=np.nan_to_num(Fr0)+np.nan_to_num(Fr2)+Frr
    Fnr=Fp[0]                       # q=0.01 row ~ non-rotating
    res[kind]=dict(Fp=Fp,Fret=Fret,Fr0=Fr0,Frr=Frr,Fnr=Fnr)
pickle.dump(dict(om=om,q=q,res=res),open('../out/subq2_%s.pkl'%tag,'wb'))
# ---- summary numbers
g=res['gm']
for qq in [0.1,0.5,1,2,3,4,5,7,10,15,20]:
    i=np.argmin(np.abs(q-qq))
    for lo,hi in [(0.005,0.02),(0.02,0.08)]:
        s=(om>=lo)&(om<hi)
        rr=np.exp(np.nanmean(np.log(np.maximum(g['Fret'][i,s],1e-300)/np.maximum(g['Fp'][i,s],1e-300))))
        rn=np.exp(np.nanmean(np.log(np.maximum(g['Fret'][i,s],1e-300)/np.maximum(g['Fnr'][s],1e-300))))
        rrr=np.exp(np.nanmean(np.log(np.maximum(g['Frr'][i,s],1e-300)/np.maximum(g['Fp'][i,s],1e-300)))) if q[i]>=6.05 else np.nan
        print('q=%5.2f [%g,%g]  F_retro/F_pro=%.2e  F_retro/F_nonrot=%.2e  F_rwave/F_pro=%.2e'%(q[i],lo,hi,rr,rn,rrr))
