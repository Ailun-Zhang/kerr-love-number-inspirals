"""Explicit full-space mean witnesses at a 0.2 Hz cutoff.
The prescribed cases include no detector selection optimization and require no orbital refits."""
import os,sys
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import numpy as np
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq
import math,csv,json
here=Path(__file__).resolve().parent
stored=here/'signals'
def check(job):
    z=dict(np.load(stored/f'receiver_{job}.npz'))
    t=z['t'];q=z['q']
    assert np.max(abs(q).sum(axis=1))<.1
    p=-.5;k=3/16
    K=np.exp(-1j*(1.6+2.*np.log(.6)))*np.prod([(p+1j*j*k)/(p-1j*j*k)for j in (1,2)])
    Z=K*np.sinc(.25/np.pi)**6*(q@np.exp(-.5j*t))
    assert abs(Z[0]-Z[1])<1.e-13 and np.allclose(Z,z['Z'],atol=1.e-13,rtol=0.)
    case=1
    C=(1-abs(Z[case])**2)/abs(1.+np.array([1.,-1.])*Z[case])**2
    assert C[0]<.95 and C[1]>1.05
    i,h=z['id']; w=z['weights'];J=z['J'][h]
    # Use the same explicit angles, independent of the grid. These are shifts at an allowed point, not minima.
    offsets=np.array([[-.00102110,-.00205813,-.00243786,.02146211],
                      [.00108691,.00218758,.00259058,-.02281478]])
    assert max(abs(offsets[:,3]))<50.
    rows=[]
    for model in ('angle','corrected'):
        v=z[model][0,:,case]
        H=np.einsum('skj,kj->ks',v[:,i,:]+offsets[:,None,:3]+offsets[:,3,None,None]*z['omega'][i][None,:,:],J)
        phasor=np.expm1(1j*H)*np.sqrt(w)[:,None]
        a,b=phasor.T
        s=np.linalg.norm(.5*(a-b));e=np.linalg.norm(.5*(a+b))
        assert s<1.519 and e<.066
        assert z['direct'][case,0]<.01584
        # .001 reserved in addition to the computed direct wave with the specified frozen spectrum.
        r=.017
        v=brentq(lambda u:ndtr(u-s)-ndtr(-u-s)-ndtr(ndtri(.05)+r),0,10)
        upper=ndtr(ndtri(2*ndtr(v)-1)+e)
        print(job,model,'s,e,cap,coverage bound',s,e,r,upper)
        rows.append(dict(job=job,model=model,carrier_norm=np.linalg.norm(np.sqrt(w)),z_re=Z[1].real,z_im=Z[1].imag,
                         C_plus=C[0],C_minus=C[1],Dplus=np.linalg.norm(a),Dminus=np.linalg.norm(b),s=s,e=e,
                         direct=z['direct'][case,0],budget=r,upper=upper))
    return rows
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    rows=check('reference')+check('dense')
    print('PASS',len(rows),'full-array comparisons')
