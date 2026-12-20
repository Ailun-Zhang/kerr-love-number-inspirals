"""Six deterministic readings, including one changed shape. Add --noise for a fixed Gaussian draw."""
import sys,os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import argparse
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'meter'))
from meter import Receiver
from continuous.sampler import Family
from read_joint import Mixture

def run(job='reference',noisy=False):
    r=Receiver(job)
    q=Family(job)
    rng=np.random.default_rng(20261220)
    def perturb(x):
        if not noisy:return x
        return x+rng.normal(size=x.shape)+1j*rng.normal(size=x.shape)
    def report(label,a,truth,read):
        strength,ratio,interval=read
        print(f'{label:<22} {float(a):+8.4f}  {float(strength):+9.5f}  {float(truth):9.6f}  {float(ratio):9.6f}   [{interval[0]:.6f}, {interval[1]:.6f}]')
    print('Grid',job,'|',('one Gaussian realization' if noisy else 'noiseless synthetic means'))
    print('Channel                     input   estimate    true C     read C      95% interval')
    c=np.load(ROOT/'meter'/f'challenge_{job}.npz')
    for index,label in [(0,'Seven, c=200'),(1,'Seven, c=238 challenge')]:
        phi=c['corrected'][1,0,index][r.in_band]
        y=r.a*np.exp(1j*phi)
        report(label,1.,q.static(1.),r.read(perturb(y)))
    s=Mixture(job)
    for a,b in ((1.,0.),(0.,1.),(-.5,.5),(-.04,-.89)):
        phi,_=s.s.phase(a,b,1.)
        y=s.a*np.exp(1j*phi[s.mask])
        report(f'Eleven, ({a:g},{b:g})',a+b,s.s.static(a,b),s.read(perturb(y)))
    print('The c=238 challenge is outside the seven-line calibration. Its displayed interval has no coverage guarantee there.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--job',choices=['reference','dense'],default='reference')
    p.add_argument('--noise',action='store_true')
    args=p.parse_args()
    run(args.job,args.noise)
