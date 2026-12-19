"""Sub-question 1: large-q envelope of retrograde g-wave torque; fit F ~ q^-p."""
import sys; sys.path.insert(0,'.')
import numpy as np, pickle
from tides import *
from hough import eigen_all, overlaps
from peaks import refine_peaks
M=Model(sys.argv[1]); tag=sys.argv[2]
if len(sys.argv)>3: set_forcing_window(float(sys.argv[3]),0.1)
qs=[3,4,5,6,8,10,14,20,28,40,56]
win=(0.02,0.06)
om=np.logspace(np.log10(win[0]),np.log10(win[1]),500)
rows=[]
for q in qs:
    N=300 if q>40 else 200
    lam,V,lw,lt=eigen_all(q,-2,N)
    i=np.where(lam>1)[0][0]           # retrograde k=0: lowest positive g-branch above r/inertial
    h,g,w,tau=overlaps(lam[i],V[:,i],q,-2,lw,lt)
    m=-2; co=np.tile([h,m*q*h,g],(len(om),1))
    res=solve(M,om,lam[i],m,co)
    F=np.abs(F_from_parts(res,[h,m*q*h,g])); Fs=np.abs(F_from_parts(res,[h,0,0]))
    FA=np.abs(F_from_parts(res,[1,0,0]))
    func=lambda o: np.abs(F_from_parts(solve(M,o,lam[i],m,np.tile([h,m*q*h,g],(len(o),1))),[h,m*q*h,g]))
    op,Fp=refine_peaks(func,om,F,maxpeaks=60)
    gm=lambda a: np.exp(np.mean(np.log(a[a>0])))
    rows.append(dict(q=q,lam=lam[i],h=h,g=g,Fmax=Fp.max() if len(Fp) else F.max(),Fgm=gm(F),Fstd_gm=gm(Fs),Fstd_max=Fs.max(),FA_gm=gm(FA)))
    print('q=%5.1f lam=%9.1f (lam/q2=%.3f) h=%.3e g=%9.2f  Fmax=%.3e Fgm=%.3e | std: max=%.3e gm=%.3e | unit-h forcing gm=%.3e'%(q,lam[i],lam[i]/q/q,h,g,rows[-1]['Fmax'],rows[-1]['Fgm'],rows[-1]['Fstd_max'],rows[-1]['Fstd_gm'],rows[-1]['FA_gm']),flush=True)
pickle.dump(rows,open('../out/subq1_%s.pkl'%tag,'wb'))
