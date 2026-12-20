"""Offline phase and noisy data generator for a continuous signed reflectivity."""
from pathlib import Path
import os,sys
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
import numpy as np
here=Path(__file__).resolve().parent
class Family:
    def __init__(self,job='reference',view='rms',model='ideal',minamp=12.):
        if job not in ('reference','dense') or view not in ('rms','fixed') or model not in ('ideal','seven','excise'):
            raise ValueError('Unknown grid, view or model')
        self.job=job;self.view=view;self.model=model;self.minamp=float(minamp)
        self.data=q=dict(np.load(here/f'continuous_{job}.npz',allow_pickle=False))
        self.W=q[view].copy()
        if model!='ideal':self.W*=q[model][:,None]
        self.mask=(self.W>0.)&(self.W>=minamp**2)
        self.W[~self.mask]=0.
        self.n=int(self.mask.sum())
        self.lines=np.where(self.mask)[1]
        self.a=np.sqrt(self.W[self.mask])
        self.template=q['template'][self.mask]
        self.J=q['J']
        p=-.5;k=3/16
        phase=np.exp(-1j*(1.6+2.*np.log(.6)))
        rotation=np.prod([(p+1j*j*k)/(p-1j*j*k)for j in (1,2)])
        self.zeta=rotation*phase*np.sinc(.5/(2*np.pi))**6*(q['taps']@np.exp(1j*p*q['drives']))
    def static(self,gamma):
        """Static ratio at the reference spin .8 for the chosen signed strength."""
        z=self.zeta*np.asarray(gamma)
        return (1.-abs(z)**2)/abs(1.+z)**2
    def phase(self,gamma,sweep,registered=False):
        """Return nominal orbital phase and componentwise allowance in the active line order.
        The default degree (8,7) polynomial approximates the registered finite response.
        At 13 supplied pairs use registered=True for an independently solved time section.
        """
        g=float(gamma);l=float(sweep)
        if not(-1.<=g<=1. and 0.<=l<=1.):raise ValueError('Strength or sweep is out of range')
        q=self.data
        val=q['pol']@(l**np.arange(8))@(g**np.arange(1,9))
        bound=abs(g)*(q['prop']+q['section']+q['trunc'])
        if registered:
            hits=np.flatnonzero(np.all(q['pairs']==np.array([g,l]),axis=1))
            if not len(hits):raise ValueError('Choose a stored (strength, sweep) pair for registered mode')
            check=q['reg'][:,:,hits[0]]
            bound=bound+abs(check-val)
            val=check
        return (val@self.J.T)[self.mask],(bound@abs(self.J.T))[self.mask]
    def mean(self,gamma,sweep,gain=1.,clock=0.,intergrid=0.,intrinsic=None,phases=None,extra=None,registered=False):
        """Complex mean after reference-phase removal. Direct radiation is not assigned a phase.
        Optional extra is a deterministic additive complex vector in whitened units.
        """
        x=np.zeros(5)if intrinsic is None else np.asarray(intrinsic,float)
        p=np.zeros(7)if phases is None else np.asarray(phases,float)
        if x.shape!=(5,) or p.shape!=(7,):raise ValueError('Expected five coefficients and seven constant phases')
        sig,_=self.phase(gamma,sweep,registered)
        q=self.data
        aa=sig+p[self.lines-1]+clock*q['F'][self.mask]+intergrid*q['D'][self.mask]+q['X'][self.mask]@x
        z=gain*self.a*np.exp(1j*aa)
        if extra is not None:
            if np.shape(extra)!=(len(z),):raise ValueError('Extra must match selected coordinates')
            z=z+extra
        return z
    def draw(self,gamma,sweep,seed=17,count=1,**kwargs):
        """Independent real and imaginary unit Gaussian noise. Rows are observations."""
        rng=np.random.default_rng(seed);mu=self.mean(gamma,sweep,**kwargs)
        noise=rng.standard_normal((int(count),2,len(mu)))
        return mu+noise[:,0]+1j*noise[:,1]
if __name__=='__main__':
    r=Family()
    print('dimension',r.n,'C(+1), C(-1)',r.static(np.array([1.,-1.])))
    y=r.draw(.61,.4,count=2,clock=-17.,intergrid=.6,intrinsic=[5.,3.,-1.,-7.,2.],phases=np.arange(7.))
    print('shape',y.shape,'first coordinate',y[0,0])
