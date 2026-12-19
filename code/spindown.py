"""Sub-question 5: tidal spin-down timescales of super-synchronous WDs."""
import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from tides import *
from rotmap import branch_funcs
from scipy.optimize import brentq
G=6.674e-8; Msun=1.989e33
path=sys.argv[1]; tag=sys.argv[2]
M=Model(path)
Mwd=M.M; R=M.R; I=M.I*Mwd*R*R; Mc=0.6*Msun
wdyn=M.wdyn
rows=[]
def F_branch(br, omh, q, nwin=121, frac=0.05):
    lam,h,g=branch_funcs(br)(q)
    m=2 if br.startswith('pro') else -2
    if not np.isfinite(lam) or lam<=0: return 0.0,0.0,0.0
    oms=omh*np.exp(np.linspace(-frac,frac,nwin))
    co=np.tile([h,m*q*h,g],(nwin,1))
    F=np.abs(solve(M,oms,lam,m,co)['Fflux'])
    Fc=F[nwin//2]
    pos=F[F>0]
    gm=np.exp(np.mean(np.log(pos))) if len(pos) else 0.0
    return Fc,gm,F.max()
def F_nonrot(omh,nwin=121,frac=0.05):
    oms=omh*np.exp(np.linspace(-frac,frac,nwin))
    F=np.abs(solve(M,oms,6.0,2,np.tile([1,0,0],(nwin,1)))['Fflux'])
    pos=F[F>0]
    return F[nwin//2], (np.exp(np.mean(np.log(pos))) if len(pos) else 0.0), F.max()
for Porb_min in [5,10,20,40]:
    Om=2*np.pi/(Porb_min*60)
    a=(G*(Mwd+Mc)/Om**2)**(1/3)
    T0=G*Mc**2/a*(R/a)**5
    for x in [0.5,0.6,0.7,0.8,0.9]:      # Ps/Porb
        Oms=Om/x
        om=2*(Oms-Om); omh=om/wdyn; q=2*Oms/om
        Fr=[0,0,0]
        parts={}
        for br in ['ret_k0','ret_k2','ret_r']:
            if br=='ret_r' and q<=6.02: parts[br]=(0,0,0); continue
            parts[br]=F_branch(br,omh,q)
        tot=[sum(parts[b][i] for b in parts) for i in range(3)]
        nr=F_nonrot(omh)
        def tsd(F): return I*(Oms-Om)/(T0*F)/3.156e7 if F>0 else np.inf
        rows.append(dict(Porb=Porb_min,x=x,omh=omh,q=q,Oms_hat=Oms/wdyn,parts=parts,tot=tot,nonrot=nr,
                         tsd_rot=[tsd(f) for f in tot],tsd_nonrot=[tsd(f) for f in nr],T0=T0,
                         TARcore=q*omh/0.12, ))
        print('P=%2d x=%.1f omh=%.4f q=%5.2f  F_rot(c,gm,max)=%.2e %.2e %.2e  F_nr=%.2e %.2e %.2e  t_sd rot(gm)=%.2e yr  nonrot(gm)=%.2e yr  ratio=%.2e  dom=%s'%(
            Porb_min,x,omh,q,*tot,*nr,tsd(tot[1]),tsd(nr[1]),(tot[1]/nr[1] if nr[1]>0 else np.nan),max(parts,key=lambda b:parts[b][1])),flush=True)
pickle.dump(rows,open('../out/spindown_%s.pkl'%tag,'wb'))
