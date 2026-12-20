"""Sample synthetic harmonic data and compare two calibrated analyses.
Recompute the synthetic figure data and compare both grids with their reference tables.
"""
import os,sys
for name in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[name]='1'
from pathlib import Path
import numpy as np
import csv, io
ref=Path(__file__).resolve().parent
out=ref/'tables'
sys.path[:0]=[str(ref),str(ref/'meter')]
from read_joint import Mixture
from meter import Receiver

def main(job,count=4096,seed=20261220):
    seven=Receiver(job);joint=Mixture(job)
    c=np.load(ref/'meter'/('challenge_'+job+'.npz'),allow_pickle=False)
    with io.StringIO(newline='') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(('profile','strength','edge','truth','response','lo','hi','p05','p50','p95','mean','cover','inner','exclude','draws'))
        for idx,m in enumerate([200,238,0]):
            for side,sgn in enumerate([1,-1] if m else [0]):
                a,b=sgn*(m==200),sgn*(m==238)
                true=joint.s.static(a,b)
                phase1=c['corrected'][1,side,idx][seven.in_band] if m else np.zeros(seven.n)
                phase2=joint.s.phase(a,b,1.)[0][joint.mask]
                for k,(q,ph,hz) in enumerate([(seven,phase1,.2),(joint,phase2,.05)]):
                    rng=np.random.default_rng(seed+idx*10+side*2+k)
                    h=q.a*np.exp(1j*ph)
                    _,r,iv=q.read(h)
                    z=[];lims=[]
                    for i in range(0,count,32):
                        shape=(min(count-i,32),q.n)
                        data=h+rng.standard_normal(shape)+1j*rng.standard_normal(shape)
                        _,d,l=q.read(data);z.extend(d);lims.extend(l)
                    z=np.asarray(z);lims=np.asarray(lims)
                    lo,hi=lims.T
                    cover=np.mean((lo<=true)&(hi>=true));inside=np.mean((lo>=.95)&(hi<=1.05))
                    exclude=np.mean((lo>1.)|(hi<1.))
                    if not (m==238 and k==0):assert cover>.975
                    if (m==238 and k==0):assert abs(r-1.)<.001 and cover<.01
                    w.writerow([m,sgn,hz,true,r,*iv,*np.quantile(z,[.05,.5,.95]),np.mean(z),cover,inside,exclude,len(z)])
                    print(job,m,sgn,hz,('%.6f %.6f [%.6f,%.6f]  cover %.4f inside %.4f exclude %.4f'%(true,r,*iv,cover,inside,exclude)),flush=True)
        actual=stream.getvalue().splitlines()
        target=(out/('recovery_'+job+'.csv')).read_text(encoding='utf8').splitlines()
        assert len(actual)==len(target)==11 and actual[0]==target[0]
        values=lambda rows: np.array([[float(q) for q in r] for r in csv.reader(rows[1:])])
        assert np.allclose(values(actual),values(target),atol=1e-9,rtol=1e-8)
        assert np.all(values(actual)[:,-1]==4096)
        print(job,'PASS: 10 simulated cases, 4096 independent noise draws per case.')
if __name__=='__main__':
    if not __debug__:raise SystemExit("Leave Python assertions enabled.")

    main('reference');main('dense',seed=20261221)
