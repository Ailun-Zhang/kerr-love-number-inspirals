"""Independent smooth source replay from the common lag bank.
Integrate the convolution of repeated signed taps and the exact polynomial B-spline density.
This checks the link between the positive and negative calculations without using source archives.
The tighter order-15, degree-7 response in modes_*.npz remains the input for smooth.py.
"""
from compact import *
from scipy.interpolate import BSpline
from scipy.special import roots_legendre
from functools import lru_cache
@lru_cache(None)
def density(j):
    src=load('evidence')['static']
    q=np.asarray(src['q'])/.1
    assert src['t']==list(range(154,247,2))
    # If S is the mean of j lags, a sum of 6j unit boxes has to be evaluated at j*S-sum(t_i).
    Q=np.polynomial.polynomial.polypow(q,j)
    nodes=np.arange(151.*j,249.*j+1.)/j
    knots=np.unique(np.r_[nodes,np.arange(151.,249.125,.25)])
    left=knots[:-1];right=knots[1:]
    x,w=roots_legendre(32)
    s=((right-left)[:,None]*.5*x+(left+right)[:,None]*.5).ravel()
    wt=((right-left)[:,None]*.5*w).ravel()
    # A cardinal B-spline of order 6j has integer knots from -3j to 3j.
    # Combine all translated B-splines by a single coefficient vector.
    coeff=np.zeros(2*len(Q)-1);coeff[::2]=Q
    pad=6*j-1
    coeff=np.pad(coeff,pad)
    kk=np.arange(-3*j-pad,2*(len(Q)-1)+3*j+pad+1)
    pdf=BSpline(kk,coeff,6*j-1,extrapolate=False)
    weight=wt*j*pdf(j*(s-154.))
    assert abs(weight.sum()-q.sum()**j)<1.e-11
    assert np.sum(abs(weight))<=1.+1.e-11
    # Interpolation polynomial at S, via 16-point Lagrange weights on -7,...,8.
    r=(s-142.)/.25
    idx=np.floor(r).astype(int)
    frac=r-idx
    samples=np.arange(-7,9)
    C=np.ones((len(s),16))
    for i,a in enumerate(samples):
        for k in samples:
            if k!=a:C[:,i]*=(frac-k)/(a-k)
    assert max(abs(C.sum(axis=1)-1))<1.e-11
    return s,weight,C,idx[:,None]+samples
def run(job):
    with np.load(DATA/f'modes_{job}.npz',allow_pickle=False)as src:
        target=src['smooth']
        J=src['J'].astype(float)
        W=src['nominal']
    H=(W@(J[:,:,None]*J[:,None,:]).reshape(len(J),9)).reshape(len(W),3,3)
    meta=load('lag_'+job)
    calc=np.zeros_like(target)
    with np.load(DATA/f'lag_{job}.npz',allow_pickle=False)as pack:
        for record in meta['transfer']:
            key=record['key'];a=record['a'];j=record['j']
            s,w,C,idx=density(j)
            gamma=np.bincount(idx.ravel(),weights=(C*(w*(s/251.)**(2*a))[:,None]).ravel(),minlength=465)
            response=pack[key+'_left'].T@((pack[key+'_right']*record['quantum'])@gamma)
            calc[:,:,0,a]+=response.reshape(501,3)
            calc[:,:,1,a]+=(-1.)**j*response.reshape(501,3)
    delta=target-calc
    norms=np.sqrt(np.maximum(0.,np.einsum('eij,eika,ejka->ka',H,delta,delta)))
    # Sum of coefficient norms bounds all 0<=lambda<=1 discrepancies between these two polynomials.
    worst=norms.sum(axis=1).max()
    print(job,'smooth from signed density versus archived 15-return polynomial',
        format(worst,'.10g'),'whitened units, uniform over the sweep interpolation')
    assert worst<1.e-3
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    for j in ('reference','dense'):run(j)
    print('PASS: independent B-spline integration against both compressed common lag banks.')
