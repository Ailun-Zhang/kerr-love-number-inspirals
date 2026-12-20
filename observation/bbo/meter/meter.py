"""Recover the signed strength of a specified smooth response from seven Kerr harmonics.
Applicable only to the calibrated resolved Gaussian experiment described in README.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import math,json,sys,csv
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from scipy.linalg import qr
here=Path(__file__).resolve().parent
def static(a,z):
    return np.real((1-a*z)/(1+a*z))
class Receiver:
    def __init__(self,job='reference',view='rms',model='ideal',radius=1.,ppm=10.,minamp=12.,clip=5.5,gain=.95):
        P=dict(np.load(here/f'receiver_{job}.npz'))
        w=P[view]*(P[model][:,None] if model!='ideal'else 1.)
        assert 0<=radius<minamp and clip<gain*(minamp-radius)
        self.sigma0=gain
        self.b=radius
        self.clip=clip
        self.ppm=ppm
        self.taps=P['taps'];self.lags=P['drives']
        p=-.5;k=3/16
        self.z=np.prod([(p+1j*j*k)/(p-1j*j*k)for j in (1,2)])*np.exp(-1j*(1.6+2.*np.log(.6)))*np.sinc(.5/(2*np.pi))**6*(self.taps@np.exp(1j*p*self.lags))
        # The extra width 0.00063 covers |chi-.8|<=1e-5 for a fixed dimensionless kernel.
        self.pad=.00063
        assert abs(self.z-.027)<1.e-7 and abs(self.taps).sum()<.0991
        self.in_band=w>=minamp**2
        self.idx,line=np.where(self.in_band)
        self.lines=np.unique(line)
        self.slices=[np.where(line==h)[0] for h in self.lines]
        self.a=a=np.sqrt(w[self.in_band])
        self.n=len(a)
        self.phi=P['template'][self.in_band]
        self.F=P['F'][self.in_band]
        self.D=P['D'][self.in_band]
        self.X=P['X'][self.in_band]
        indicator=np.column_stack([line==t for t in self.lines]).astype(float)
        self.Z=np.column_stack((indicator,self.F,self.D,self.X))
        # One nuisance column per line, one physical clock, a measured carrier difference,
        # and the five orbital phase-derivative columns. Remove even very weak directions.
        H=self.Z*a[:,None]; norms=np.linalg.norm(H,axis=0)
        Q,R,piv=qr(H/norms,pivoting=True,mode='economic')
        v=a*self.phi
        m=v-Q@(Q.T@v)
        self.d=np.linalg.norm(m)
        self.u=m/self.d
        self.leak=np.linalg.norm(self.u@H)
        self.diag=abs(R.diagonal()).min()
        assert self.diag>1e-10 and self.leak<1.e-8
        # Both deterministic and stochastic angular costs.
        self.eta=eta=np.arcsin(radius/a)
        self.dev=dev=np.arcsin(clip/(gain*(a-radius)))
        self.phase_width=eta+dev
        self.var=np.linalg.norm(self.u*a*dev/clip)
        self.shift=np.max(a*eta)+1e-6
        self.pbad=2*self.n*ndtr(-clip)
        self.width=1.97*self.var+self.shift
        self.half=self.width/self.d
        self.turns=[]
        self.maxstep=0.
        self.order=np.empty_like(line)
        for k,S in enumerate(self.slices):
            self.order[S]=k
            dx=np.diff(self.X[S],axis=0)
            inc=np.diff(self.D[S])
            error=(50*abs(np.diff(self.F[S]))+.5*abs(inc)+ppm*abs(dx).sum(axis=1)+
                abs(np.diff(self.phi[S]))+self.phase_width[S[1:]]+self.phase_width[S[:-1]])
            self.turns.append(float(max(error,default=0.)))
            self.maxstep=max(self.maxstep,self.turns[-1])
        assert self.maxstep<np.pi
        # Acceptance with the continuous parameter interval. Use 0.89 to cover the static spin variation.
        self.cover=1.-self.pbad-2.*ndtr(-1.97)
        self.power=1.-self.pbad-2.*ndtr(-(.89*self.d-self.width-self.shift)/self.var)
        self.risk=2.*ndtr(-(self.d/2-self.shift)/self.var)+self.pbad
        # One-sided condition that the padded static interval excludes 1.0 at either full strength.
        self.reject=1.-self.pbad-ndtr(-(.988*self.d-self.width-self.shift)/self.var)
        assert static(.012,self.z)+self.pad<1 and static(-.012,self.z)-self.pad>1
        assert static(-.89,self.z)+self.pad<1.05 and static(.89,self.z)-self.pad>.95
        self.record=dict(job=job,view=view,model=model,radius=radius,ppm=ppm,cut=minamp,clip=clip,gain=gain,n=self.n,
                         rho=np.linalg.norm(a),d=self.d,peak=self.maxstep,shift=self.shift,sd=self.var,
                         pbad=self.pbad,half=self.half,coverage=self.cover,kerr_success=self.power,reject_endpoints=self.reject,three_way_bound=self.risk,
                         QRsmall=self.diag,leak=self.leak)
    def read(self,x,detail=False):
        """Last index lists the retained positive-amplitude entries in np.where order.
        Components have independent N(0,1) real and imaginary noise. Do not normalize by the observed amplitude.
        """
        z=np.asarray(x)
        assert z.shape[-1]==self.n
        p=np.angle(z*np.exp(-.5j*self.D))
        r=np.empty_like(p)
        for S in self.slices:
            r[...,S]=np.unwrap(p[...,S],axis=-1)
        score=(r*self.a)@self.u
        amp=np.clip(score/self.d,-1.,1.)
        low=np.clip(amp-self.half,-1.,1.)
        high=np.clip(amp+self.half,-1.,1.)
        ratio=static(amp,self.z)
        ci=np.stack([static(high,self.z)-self.pad,static(low,self.z)+self.pad],axis=-1)
        if detail:return amp,ratio,ci,score
        return amp,ratio,ci
def audit():
    rec=[]
    for job in ('reference','dense'):
        for view in ('rms','fixed'):
            for model in ('ideal','excise'):
                for b in (.15,.5,1.,1.3,1.5):
                    q=Receiver(job,view,model,b)
                    assert q.cover>.951
                    rec.append(q.record)
                    if view=='rms'and b in (.5,1.,1.5):
                        print(job,model,b,*[round(q.record[t],7)for t in ['n','d','peak','sd','shift','half','coverage','kerr_success','reject_endpoints','three_way_bound']])
    return rec
def table(path,records):
    with open(path,'w',encoding='utf8',newline='')as f:
        g=csv.DictWriter(f,list(records[0]))
        g.writeheader();g.writerows(records)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    tab=audit()
    table(here/'risk.csv',tab)
