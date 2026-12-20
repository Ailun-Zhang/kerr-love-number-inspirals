"""Deterministic-seed code checks for the two tapered statistical readers.

These synthesize independent normalized rows after covariance completion.
They do not simulate a raw time stream or independently validate the noise PSD.
"""
import sys,csv
from pathlib import Path
from read_joint import Mixture, np
ROOT=Path(__file__).resolve().parent
def run(job,k,seed,count=256):
    z=np.load(ROOT/'joint'/f'stress_{job}.npz')
    W,c,L=(z[name+str(k)] for name in ['W','contrast','local'])
    r=Mixture(job,'K'+str(k),profile=(W,c,L))
    assert r.info['lift_ok'] and r.b==1.
    mask=r.mask
    local=L[mask]
    norm=np.linalg.norm(r.c)
    assert abs(norm-1.)<1.e-10
    examples=[(0.,0.,0.),(1.,0.,0.),(0.,1.,1.),(-.5,.5,1.),(-.04,-.89,0.),(.25,.5,.35),(-.6,-.1,.83)]
    rng=np.random.default_rng(seed)
    ans=[]
    for a,b,lam in examples:
        phase,_=r.s.phase(a,b,lam)
        truth=r.s.static(a,b)
        # Use fixed adverse signs on nonzero score components. Each deterministic additive
        # error is a rotation by at most its relative linear envelope divided by the modulus.
        sign=1. if a+b<=0 else -1.
        offset=sign*(.70*r.c+.80*np.sign(r.c)*local)
        error=np.abs(r.a*np.expm1(1j*offset/r.a))
        assert (error<=.70*abs(r.c)+.80*local+1.e-10).all()
        cov=prec=exclude=0;maximum=0.
        for i in range(0,count,32):
            n=min(32,count-i)
            alpha=rng.uniform(-np.pi,np.pi,(n,len(r.blocks)))
            grid=rng.choice([0.,1.],n)
            clock=rng.choice([-50.,50.],n)
            intrinsic=rng.choice([-10.,10.],size=(n,5))
            total=phase[mask]+offset/r.a+alpha[:,r.lines]+clock[:,None]*r.F+grid[:,None]*r.D+intrinsic@r.X.T
            mean=r.gain*r.a*np.exp(1j*total)
            # Check the unwrapped score residual before clipping the estimate at +/-1.
            y=r.read(mean)[0]
            err=abs(r.d*(y-a-b)-r.c@offset)
            maximum=max(maximum,err.max())
            assert maximum<=r.info['max_score']+1.e-7
            real=rng.standard_normal(mean.shape);imag=rng.standard_normal(mean.shape)
            interval=r.read(mean+real+1j*imag)[2]
            cov+=np.sum((interval[:,0]<=truth)&(interval[:,1]>=truth))
            prec+=np.sum((interval[:,0]>=.95)&(interval[:,1]<=1.05))
            exclude+=np.sum((interval[:,0]>1.)|(interval[:,1]<1.))
        ans.append(dict(job=job,method=k,alpha=a,beta=b,sweep=lam,truth=truth,draws=count,seed=seed,
               coverage=cov/count,containment=prec/count,exclude_one=exclude/count,preclip_residual=maximum))
    return ans
def records():
    return [v for i,job in enumerate(['reference','dense']) for k in [32,14] for v in run(job,k,85321+100*i+k)]
if __name__=='__main__':
    from tasks import compare
    rows=records()
    compare('taper_injections',rows,atol=4.e-8)
    print('Post-extraction tapered tests verified',sum(r['draws']for r in rows),'draws across',len(rows),'cases')
