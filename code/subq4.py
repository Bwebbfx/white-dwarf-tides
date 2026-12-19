import sys; sys.path.insert(0,'.')
import numpy as np, pickle
models=[('co06_hot_de','CO 0.6, Tc=1e7, diffusive eq.'),('co06_warm_de','CO 0.6, Tc=4e6, diffusive eq.'),('co06_hot_w002','CO 0.6, Tc=1e7 K, w=0.02 (baseline)'),('co06_hot','CO 0.6, Tc=1e7 K, w=0.15 (smooth)'),('co06_warm_w002','CO 0.6, Tc=4e6 K, w=0.02'),('co06_cool_w002','CO 0.6, Tc=2e6 K, w=0.02'),('he03_w002','He 0.3, Tc=1e7 K, w=0.02')]
def gm(a):
    a=np.abs(a); a=a[(a>0)&np.isfinite(a)]; return np.exp(np.mean(np.log(a))) if len(a) else np.nan
rows=[]
for tag,lab in models:
    try:
        P=pickle.load(open('../out/smap_%s_pro_k0.pkl'%tag,'rb')); R=pickle.load(open('../out/smap_%s_ret_k0.pkl'%tag,'rb')); Rr=pickle.load(open('../out/smap_%s_ret_r.pkl'%tag,'rb'))
    except FileNotFoundError: print('missing',tag); continue
    om=P['om']; q=P['q']
    def win(lo,hi): return (om>=lo)&(om<hi)
    nr={w:gm(P['F'][0][win(*w)]) for w in [(0.005,0.02),(0.02,0.08)]}
    row=dict(tag=tag,lab=lab,nr=nr)
    for qq in [2,3.4,5,10,20]:
        i=np.argmin(abs(q-qq))
        for w in [(0.005,0.02),(0.02,0.08)]:
            row[('ret/nr',qq,w)]=gm(R['F'][i][win(*w)])/nr[w]
            row[('pro/nr',qq,w)]=gm(P['F'][i][win(*w)])/nr[w]
    # r-wave vs prograde at q~10 low frequency, only where r-wave propagates
    for qq in [7,10,20]:
        j=np.argmin(abs(Rr['q']-qq)); i=np.argmin(abs(q-qq)); s=win(0.002,0.015)&(np.abs(Rr['F'][j])>0)
        row[('r/pro',qq)]=gm(Rr['F'][j][s])/gm(P['F'][i][s]) if s.sum() else np.nan
        row[('rmax',qq)]=om[np.abs(Rr['F'][j])>0].max() if (np.abs(Rr['F'][j])>0).any() else np.nan
    # location of weakest retro response vs q (gm over 0.005-0.08)
    rr=np.array([gm(R['F'][i][win(0.005,0.08)]) for i in range(len(q))]); row['qweak']=q[np.nanargmin(rr)]
    rows.append(row)
    print('\n%s'%lab)
    print('  non-rot gm F: [0.005,0.02]=%.2e  [0.02,0.08]=%.2e'%(nr[(0.005,0.02)],nr[(0.02,0.08)]))
    print('  retro/nonrot (gm) [0.005,0.02]: '+'  '.join('q=%g:%.1e'%(qq,row[('ret/nr',qq,(0.005,0.02))]) for qq in [2,3.4,5,10,20]))
    print('  retro/nonrot (gm) [0.02,0.08]: '+'  '.join('q=%g:%.1e'%(qq,row[('ret/nr',qq,(0.02,0.08))]) for qq in [2,3.4,5,10,20]))
    print('  pro/nonrot   (gm) [0.02,0.08]: '+'  '.join('q=%g:%.2f'%(qq,row[('pro/nr',qq,(0.02,0.08))]) for qq in [2,5,10,20]))
    print('  r-wave/prograde (gm, 0.002-0.015): '+'  '.join('q=%g:%.1e (r-wave cut-off at omega=%.3f)'%(qq,row[('r/pro',qq)],row[('rmax',qq)]) for qq in [7,10,20]))
    print('  q of weakest retrograde k=0 response: %.2f'%row['qweak'])
pickle.dump(rows,open('../out/subq4_models.pkl','wb'))
