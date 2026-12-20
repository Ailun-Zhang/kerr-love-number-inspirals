"""NumPy-only seven-line angle box audit. The inputs are frozen local
angular sensitivities. No signal amplitudes are refitted. Leave assertions on.
"""
from pathlib import Path
from itertools import product
from math import comb,pi
import numpy as np
root=Path(__file__).resolve().parent
def center(X,w):return X-(w@X)/w.sum()
def compress(P,W,J):
    z=[];zero=[]
    for h,w in zip(J,W.T):
        idx=w>0
        b=np.einsum('tcj,c->tj',P[idx],h)
        z.append(np.sqrt(w[idx,None])*center(b,w[idx]))
    return np.vstack(z)
def check_svd(w,J,A,O,D):
    X=compress(A,w,J)
    Q=compress(np.stack([O,D],axis=-1),w,J)
    Z=X-Q@np.linalg.lstsq(Q,X,rcond=None)[0]
    u,s,v=np.linalg.svd(Z,full_matrices=False)
    coords=s[:,None]*v
    radii=abs(coords).sum(axis=1)
    vert=np.array(list(product([-1.,1.],repeat=5)))
    total=vert@coords.T
    tails=[np.linalg.norm(total[:,k:],axis=1).max() for k in range(6)]
    print('singular',s,'radii',radii,'tails',np.round(tails,8))
    assert tails[2]<1.5391 and tails[3]<.293
def minimize_box(u,B):
    # Convex two-variable least squares on [-1,1]^2, including each edge.
    trial=[np.clip(np.linalg.lstsq(B,-u,rcond=None)[0],-1.,1.)]
    for i in (0,1):
        for sign in (-1.,1.):
            p=np.zeros(2);p[i]=sign
            v=B[:,1-i]
            p[1-i]=np.clip(-v@(u+B[:,i]*sign)/(v@v),-1.,1.)
            trial.append(p)
    losses=[np.linalg.norm(u+B@t)for t in trial]
    i=np.argmin(losses)
    point=trial[i];r=u+B@point;grad=B.T@r
    gap=2*(point@grad+abs(grad).sum())
    assert gap<1.e-8
    return np.sqrt(r@r-max(0.,gap)-1.e-7)
def lower(z,side):
    W=z['W'];J=z['J'];C=z['corrected'][:,:,side,:]
    n=C.shape[2]
    # Re-expand in t=2 lambda-1, |t|<=1.
    H=C@np.array([[comb(i,j)*.5**i if i>=j else 0. for j in range(n)] for i in range(n)])
    Q=compress(H,W,J)
    high=np.linalg.norm(Q[:,2:],axis=0).sum()
    rad=np.linalg.norm(np.sqrt(W)*(z['radius'][:,:,side]@abs(J.T)))
    assert high+rad<.000301
    # The global candidate distance, before any extra direct-radiation allowance.
    threshold=8.20
    target=threshold+high+rad+1.e-6
    bounds=np.array([100.,20.,20.,20.,20.,20.,1.,1.])
    C=np.concatenate([z['Omega'][:,:,None],z['A'],z['D'][:,:,None],H[:,:,1:2]],axis=2)
    blocks=[];worst=0.
    for j,w in zip(J,W.T):
        use=w>0;w=w[use]
        a=np.sqrt(w)
        assert np.min(a)>target/2
        b=2*np.arcsin(target/(2*a))
        x=np.einsum('tck,c->tk',C[use],j);y=H[use,:,0]@j
        edges=abs(np.diff(y))+abs(np.diff(x,axis=0))@bounds+b[1:]+b[:-1]
        worst=max(worst,edges.max())
        assert edges.max()<2*pi-1.e-6
        g=w*np.sinc(.5*b/pi)**2
        blocks.append(np.sqrt(g[:,None])*center(np.column_stack([y,x]),g))
    T=np.vstack(blocks);basis=T[:,1:7]
    Q=np.linalg.qr(basis/np.linalg.norm(basis,axis=0),mode='reduced')[0]
    z0=T[:,[0,7,8]];rem=z0-Q@(Q.T@z0)
    value=minimize_box(rem[:,0],rem[:,1:])
    print('c200 side',side,'max adjacent',worst,'discard',high+rad,'rhs',target,'lower in surrogate',value)
    assert value>target
def feasible(z,side):
    W=z['W'];J=z['J']
    x=z['fit238'][side]
    assert abs(x[0])<=100 and abs(x[1:6]).max()<=20 and abs(x[6])<=1
    for mode in ['ang238','corr238']:
        p=(z[mode][side]+x[0]*z['Omega']+z['A']@x[1:6]+z['D']*x[6])@J.T
        a=np.angle((W*np.exp(1j*p)).sum(axis=0))
        dist=np.linalg.norm(np.sqrt(W)*np.expm1(1j*(p-a)))
        print('c238',mode,'branch',side,'achieved at lambda=1',dist)
        assert dist<.707
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Leave assertions enabled')
    for job in ('reference','dense'):
        z=dict(np.load(root/f'fit_{job}.npz',allow_pickle=False))
        print(job,'rho',np.sqrt(z['W'].sum()))
        check_svd(z['W'],z['J'],z['A'],z['Omega'],z['D'])
        for sign in (0,1):lower(z,sign);feasible(z,sign)
    print('PASS: c200 distance >8.20 in the specified linearized angular family for both signs and all chirps. c238 candidates <.707 at lambda=1.')

