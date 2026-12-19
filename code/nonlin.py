"""Wave nonlinearity k_r|xi_r| at r_out (and WKB-extrapolated outward) and TAR validity diagnostics."""
import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from tides import *
from rotmap import branch_funcs
G=6.674e-8; Msun=1.989e33
M=Model(sys.argv[1]); tag=sys.argv[2]
Mc=0.6*Msun
rr=np.linspace(0.99,0.999,200)
bgs=np.array([M.bg(x) for x in rr])
def kxi(br,omh,q,eps_hat,nwin=61,frac=0.05):
    if br=='nonrot': lam,h,g,m=6.0,1.0,0.0,2; co=[1,0,0]
    else:
        lam,h,g=branch_funcs(br)(q); m=2 if br.startswith('pro') else -2; co=[h,m*q*h,g]
    if not np.isfinite(lam) or lam<=0: return np.nan,np.nan,np.nan
    oms=omh*np.exp(np.linspace(-frac,frac,nwin))
    res=solve(M,oms,lam,m,np.tile(co,(nwin,1)))
    xw=(res['xw_parts']*np.array(co)).sum(-1)
    k=np.abs(res['kout'].imag)
    kx=k*2*np.abs(xw)*eps_hat*np.sqrt(W22SQ)
    # WKB extrapolation factor to max over r in [0.99,0.999] where still propagating
    N2o,_,_,_,_,_,rhoo=M.bg(0.99)
    fac=[]
    for o in oms:
        N2=bgs[:,0]; ic2=bgs[:,3]; rho=bgs[:,6]
        L2=lam/(rr**2*ic2)
        ok=(N2>o*o)&(L2>o*o)
        f=np.sqrt(np.sqrt(np.maximum(N2,0)/N2o)*rhoo/rho)*(0.99/rr)**2.5
        fac.append(f[ok].max() if ok.any() else 1.0)
    kx_ext=kx*np.array(fac)
    return kx[nwin//2], np.nanmax(kx), np.nanmax(kx_ext)
rows=[]
for P in [5,10,20,40,60]:
    Om=2*np.pi/(P*60); a=(G*(M.M+Mc)/Om**2)**(1/3); eps_hat=(Mc/M.M)*(M.R/a)**3
    for x in [0.5,0.7,0.9,1.1,1.5,2.0]:     # Ps/Porb ; >1 sub-synchronous (prograde)
        Oms=Om/x; om=2*abs(Oms-Om); omh=om/M.wdyn; q=2*Oms/om
        if x<1:
            brs=['ret_k0','ret_r'] if q>6.02 else ['ret_k0']
        else:
            brs=['pro_k0']
        out={br:kxi(br,omh,q,eps_hat) for br in brs}
        out['nonrot']=kxi('nonrot',omh,q,eps_hat)
        rows.append(dict(P=P,x=x,omh=omh,q=q,out=out,TAR_spike=2*Oms/M.wdyn/1.8))
        print('P=%2d Ps/P=%.1f omh=%.4f q=%6.2f 2Om_s/N_spike=%.2f  '%(P,x,omh,q,2*Oms/M.wdyn/1.8)+'  '.join('%s: kxi(c)=%.1e max=%.1e ext=%.1e'%(b,*v) for b,v in out.items()),flush=True)
pickle.dump(rows,open('../out/nonlin_%s.pkl'%tag,'wb'))
