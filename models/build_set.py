import sys
sys.path.insert(0,'../wdmodel')
import wd
for name,kw in [('co06_warm_w002',dict(M=0.6,Tc=4e6,core='CO',MHe_frac=1e-2,MH_frac=1e-4)),
                ('co06_cool_w002',dict(M=0.6,Tc=2e6,core='CO',MHe_frac=1e-2,MH_frac=1e-4)),
                ('he03_w002',dict(M=0.3,Tc=1e7,core='He',MHe_frac=None,MH_frac=1e-3))]:
    mod=wd.build_model(widths=(0.02,0.02),verbose=False,**kw)
    wd.save_model(mod,name+'.npz'); print(name,'R=%.4e'%mod['R'],flush=True)
