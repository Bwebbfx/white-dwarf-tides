import sys
sys.path.insert(0,'../wdmodel')
import wd
mod=wd.build_model(M=0.6,Tc=1e7,core='CO',MHe_frac=1e-2,MH_frac=1e-4,widths=(0.02,0.02),Ncore=18000,Nenv=18000,Ntrans=7000,verbose=False)
wd.save_model(mod,'co06_hot_w002_fine.npz'); print('ok',len(mod['r']))
