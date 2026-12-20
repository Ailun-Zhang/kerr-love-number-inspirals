"""Rebuild the two response-vs-bandwidth tracks with equal total eleven-harmonic power.
Inputs are in the observation directory. No optimization using synthetic or observed signals.
"""
from pathlib import Path
import csv,sys,os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
base=Path(__file__).resolve().parents[1]/'observation'/'bbo'
sys.path.insert(0,str(base))
from read_joint import Joint,Mixture
src=Path(__file__).resolve().parent.parent/'data'
dst=src.parent/'build'/'design'
dst.mkdir(exist_ok=True,parents=True)
M=4.925490947641267e-6*1.203635740014*1.4/3e-5
def scan(job):
    s=Joint(job);f=np.abs(s.data['F'])/(2*np.pi*M)
    W=s.W;lo=f<.2
    g=W[lo].sum()/(W[f>=.09].sum()-W[~lo].sum())-1.
    specs=[('cut',x,0.)for x in [.05,.0525,.055,.0575,.060,.065,.07,.075,.08,.085,.09,.095,.10,.12]]
    specs+=[('extra',.05,x)for x in [0.,.10,.25,g,.50,.75,1.,1.25,1.5]]
    rows=[]
    for mode,cut,extra in specs:
        w=W*(f>=cut)/(1.+extra*lo)
        r=Mixture(job,mode='scan',profile=(w,None,None))
        rows.append(dict(track=mode,edge=cut,noise=extra,n_read=(w>0).sum(),n_used=r.n,
            rho_all=np.sqrt(w.sum()),relative=np.sqrt(w.sum()/W.sum()),rho_used=r.q['rho'],
            d=r.d,B=r.bias,sd=r.sd,steps=r.info['lift_separate'],coverage=r.coverage,
            success=max(0.,r.precise),exclusion=max(0.,r.exclusion)))
    pair=[r for r in rows if r['edge']==.09 or r['noise']==g]
    assert abs(pair[0]['rho_all']-pair[1]['rho_all'])<1.e-9 and pair[1]['success']>.9753
    with (dst/f'design_{job}.csv').open('w',encoding='utf8',newline='')as out:
        wr=csv.DictWriter(out,fieldnames=list(rows[0].keys()),lineterminator='\n')
        wr.writeheader();wr.writerows(rows)
    with (src/f'design_{job}.csv').open(encoding='utf8') as regular:
        for row, expected in zip(rows,csv.DictReader(regular),strict=True):
            for key,x in row.items():
                if key=='track': assert x==expected[key]
                else: assert np.isclose(x,float(expected[key]),rtol=1e-7,atol=2e-7),key
    for t in pair:print(job,t['track'],*[round(t[k],7)for k in ['relative','rho_all','d','success','coverage']])
if __name__=='__main__':
    for job in ('reference','dense'):scan(job)
