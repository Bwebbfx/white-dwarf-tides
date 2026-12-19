import sys, time
sys.path.insert(0,'../wdmodel')
import wd
for w in [float(x) for x in sys.argv[1:]]:
    t=time.time()
    mod=wd.build_model(M=0.6,Tc=1e7,core='CO',MHe_frac=1e-2,MH_frac=1e-4,widths=(w,w),verbose=False)
    wd.save_model(mod,'co06_hot_w%04d.npz'%int(round(w*1000)))
    print('built w',w,time.time()-t,flush=True)
