"""Contrast for calibrated mixtures and the conditional continuous-phase bound.
The physical profiles enter through the verified reduced propagation package.
"""
from pathlib import Path
import os,sys,csv,json
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.special import ndtr
here=Path(__file__).resolve().parent
source=here/'joint'
sys.path.insert(0,str(source))
from replay import Joint
class NoLiftCertificate(ValueError):
    pass

class Mixture:
    def __init__(self,job='reference',mode='ideal',b=1.,clip=5.55,ppm=10.,gain=.95,profile=None):
        self.s=s=Joint(job)
        self.job=job;self.mode=mode
        self.gain=gain;self.b=b
        if profile is not None:
            w,u,leak=profile
        else:w,u,leak=(None if mode=='ideal' else s.weights(cut=1.,kind=mode)),None,None
        d=s.certify(W=w,contrast=u,b=b,clip=clip,gain=gain,ppm=ppm,local=leak)
        if not d['lift_ok']:
            raise NoLiftCertificate(f"largest step {d['lift_separate']:.9f} >= pi")
        self.info=d;self.Y=y=s.data
        self.mask=m=s.active
        i,h=np.where(m)
        self.blocks=[np.flatnonzero(h==line)for line in range(len(s.J))]
        self.n=len(i)
        self.lines=h
        self.z=s.zeta[0];self.pad=.00063
        assert abs(np.diff(s.zeta)[0])<1.e-12
        self.a=np.sqrt(s.W[m]if w is None else w[m])
        self.c=s.contrast[m]
        self.d=d['d'];self.D=y['D'][m]
        self.F=y['F'][m];self.X=y['X'][m]
        assert self.n==d['n'] and np.max(abs(y['tmpl'][m].T@(self.a*self.c)-self.d))<1.e-7
        # An explicit reserve also covers the final numeric orthogonality tolerance.
        self.bias=d['angular_bias']+d['max_score']+.00001
        self.sd=d['sigma']
        self.width=(self.bias+1.97*self.sd)/self.d
        self.coverage=1.-d['pbad']-2*ndtr(-1.97)
        self.precise=1.-d['pbad']-2*ndtr(-(.89*self.d-2*self.bias-1.97*self.sd)/self.sd)
        self.exclusion=1.-d['pbad']-ndtr(-(.988*self.d-2*self.bias-1.97*self.sd)/self.sd)
        self.q=dict(job=job,case=mode,radius=b,n=self.n,rho=d['rho'],sensitivity=self.d,worst_step=d['lift_separate'],
          calib=d['max_score'],anglebias=d['angular_bias'],unwrapped=self.bias,sd=self.sd,plink=d['pbad'],
          coverage=self.coverage,half=self.width,Kerr_lower=self.precise,extreme_lower=self.exclusion)
    def static(self,v):return np.real((1.-v*self.z)/(1.+v*self.z))
    def read(self,x):
        x=np.asarray(x)
        assert x.shape[-1]==self.n
        p=np.angle(x*np.exp(-.5j*self.D))
        Y=np.empty_like(p)
        for l in self.blocks:Y[...,l]=np.unwrap(p[...,l],axis=-1)
        y=Y@(self.a*self.c)/self.d
        t=np.clip(y,-1.,1.)
        low=np.clip(t-self.width,-1.,1.);hi=np.clip(t+self.width,-1.,1.)
        ci=np.stack((self.static(hi)-self.pad,self.static(low)+self.pad),axis=-1)
        return y,self.static(t),ci
def simulate(r,R=512,seed=9318):
    rng=np.random.default_rng(seed)
    cells=[]
    cases=[(0,0,.5),(1.,0.,1.),(-1.,0.,1.),(0.,1.,1.),(0.,-1.,0.),(.3,.7,.5),
           (-.5,.5,1.),(.4,-.2,.125),(.72,.13,.877),(-.31,-.55,.1875),(-.2,-.4,.9)]
    for k,(x,y,lm)in enumerate(cases):
        true=r.s.static(x,y)
        phase=r.s.phase(x,y,lm)[0][r.mask]
        for bias in (0.,.7):
            sums=np.zeros(5);maxerr=0
            for it in range(0,R,32):
                n=min(32,R-it)
                angles=rng.uniform(-np.pi,np.pi,(n,len(r.blocks)))
                tilt=rng.choice([-10.,10.],size=(n,5));time=rng.choice([-50.,50.],size=n)
                coeff=rng.choice([0.,1.],size=n)
                residual=-bias if x+y>0 else bias
                ph=phase+angles[:,r.lines]+time[:,None]*r.F+coeff[:,None]*r.D+tilt@r.X.T+residual*r.c/r.a
                m=r.gain*r.a*np.exp(1j*ph)
                noiseless=r.read(m)[0]
                maxerr=max(maxerr,float(np.max(abs((noiseless-(x+y))*r.d-residual))))
                samples=m+rng.normal(size=m.shape)+1j*rng.normal(size=m.shape)
                t,v,c=r.read(samples)
                sums+=np.array([np.sum((c[:,0]<=true)&(true<=c[:,1])),np.sum((c[:,0]>=.95)&(c[:,1]<=1.05)),
                     np.sum((c[:,0]>1)|(c[:,1]<1.)),np.sum(v),np.sum((t-x-y)**2)])
            assert maxerr<=r.info['max_score']+1e-6
            p,g,b,ave,rm=sums/R
            cells.append(dict(job=r.job,mode=r.mode,alpha=x,beta=y,lam=lm,trend=abs(bias),draws=R,true=true,
                coverage=p,agreement=g,exclude=b,mean=ave,rms_strength=np.sqrt(rm),residual=maxerr))
    return cells
def export(name,src):
    # Interactive runs print summaries and leave the reference tables unchanged.
    print(name, len(src), 'rows evaluated')
if __name__=='__main__':
    rows=[];cases=[]
    for u,job in enumerate(('reference','dense')):
      for j,mode in enumerate(('ideal','epoch','pair')):
        for b in [1.,1.5]:
            r=Mixture(job,mode,b)
            rows.append(r.q)
            print(job,mode,b,*[round(float(r.q[k]),6)for k in ('sensitivity','worst_step','unwrapped','sd','coverage','half','Kerr_lower','extreme_lower')],flush=True)
            if b==1. and mode!='pair'and 'sample' in sys.argv:
                items=simulate(r,seed=28324+2*u+j)
                cases.extend(items)
                print('coverage check',min(t['coverage'] for t in items),flush=True)
    export('mixed_risks',rows)
    if cases:export('mixed_samples',cases)
