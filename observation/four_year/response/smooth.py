"""Recompute the smooth-kernel upper certificate from full weighted mode triplets.
Data reduction starts after the echo and orbit integration. No waveform model is inferred from a PSD."""
from compact import *
from scipy.special import ndtri,ndtr
from scipy.optimize import brentq
def dual(G,delta,N=65536):
    xx,xy,yy=G[0,0],G[0,1],G[1,1]
    a=np.sqrt((xx-2*xy+yy)/4)
    c=(xx-yy)/(4*a)
    b=np.sqrt(max(0.,(xx+2*xy+yy)/4-c*c))
    assert a>abs(c)>0 and b>0
    alpha=ndtr(ndtri(.05)+delta)
    # Match the two exponential tilts at the endpoints of the normal likelihood interval.
    v=brentq(lambda t:ndtr(t-a)-ndtr(-t-a)-alpha,0.,a+8,xtol=2.e-14)
    u1,u2=c+a,c-a
    common=np.exp((a*a-c*c)/2)/np.sinh(2*a*v)
    m1=common*np.sinh((a-c)*v)
    m2=common*np.sinh((a+c)*v)
    # The likelihood factor is convex. The hinge integral decreases with that factor,
    # so the exact cell minimum gives an upper Riemann sum after integrating the second Gaussian.
    grid=np.linspace(-10.,10.,N+1)
    minimum=(np.log((-u2*m2)/(u1*m1))+(u1**2-u2**2)/2)/(u1-u2)
    x=np.clip(minimum,grid[:-1],grid[1:])
    d=m1*np.exp(u1*x-.5*u1**2)+m2*np.exp(u2*x-.5*u2**2)
    q=b/2-np.log(d)/b
    tail=2*ndtr(-10.)+2.1e-9
    return alpha*(m1+m2)+np.diff(ndtr(grid))@np.maximum(0.,ndtr(q)-d*ndtr(q-b))+tail
def run(job):
    with np.load(DATA/f'modes_{job}.npz',allow_pickle=False) as src:
        orders=src['J'].astype(float)
        Y=src['smooth'] # (epoch, three intrinsic phases, two signs, eight Taylor coefficients)
        ledger=load('evidence')[job]
        for tag,name in [('mesh','nominal'),('mesh_clean','clean')]:
            W=src[name]
            H=(W@(orders[:,:,None]*orders[:,None,:]).reshape(len(orders),9)).reshape(len(W),3,3)
            atol=2.e-10
            records=[]
            for i,row in enumerate(ledger[tag]):
                t=(i+.5)/12
                tr=np.array([[comb(k,j)*t**(k-j) if j<=k else 0. for j in range(8)] for k in range(8)])
                shifted=Y@tr
                norm=np.sqrt(np.maximum(0.,np.einsum('nil,nipk,nlpk->pk',H,shifted,shifted)))
                spread=max(norm[:,1:]@((1/24)**np.arange(1,8)))
                assert abs(spread-float(row['spread']))<atol
                # Use all 2051 or 2120 modes, both quadratures, no tangent likelihood.
                phases=(shifted[:,:,:,0].transpose(0,2,1)@orders.T).transpose(0,2,1).reshape(-1,2)
                wi=W.ravel()
                x=(np.cos(phases)-1.)
                y=np.sin(phases)
                G=(x.T*wi)@x+(y.T*wi)@y
                old=np.array([[row['gram11'],row['gram12']],[row['gram12'],row['gram22']]],float)
                err=abs(old-G).max()
                assert err<atol,err
                tail=float(row['tail'])
                assert 0.<tail<.0011
                # Deterministic whitened radius at each midpoint.
                total=spread+tail+.18
                upper=dual(G,total)
                assert abs(upper-float(row['upper_18']))<atol
                records.append((upper,err))
            u=max(v[0] for v in records)
            assert u<(.12730 if name=='nominal' else .13825)
            print(job,name,'lines',len(orders),'rho',round(np.sqrt(W.sum()),5),'max Gram error',
                  format(max(v[1]for v in records),'.2g'),'worst upper',format(u,'.10f'))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    for job in ('reference','dense'):run(job)
    print('PASS: all 48 periodic Gram matrices and likelihood upper sums.')
