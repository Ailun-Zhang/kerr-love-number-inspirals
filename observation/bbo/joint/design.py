"""Deterministic optional contrast design, independent of data."""
from replay import np
def soft(v,s):return np.sign(v)*np.maximum(0.,abs(v)-s)

def fit(z,W,local,factor=.89,weighted=False,b=1.,clip=5.55,gain=.95):
    m=(W>=144.)&z['mask']
    a=np.sqrt(W[m]);line=np.where(m)[1]
    H=np.column_stack([line==h for h in np.unique(line)])
    X=a[:,None]*np.column_stack([H,z['F'][m],z['D'][m],z['X'][m],z['tmpl'][m]@np.array([1.,-1.])])
    L=local[m]
    scale=2.*a*np.arcsin(L/a)
    inv=np.ones_like(a)
    if weighted:
        sigma=a*np.arcsin(clip/(gain*(a-b-L)))/clip
        inv=1./np.sqrt(sigma*sigma+b*.54)
    Y=inv[:,None]*X
    Q,R=np.linalg.qr(Y/np.linalg.norm(Y,axis=0),mode='reduced')
    assert np.min(abs(R.diagonal()))>1.e-10
    v=inv*factor*a*z['tmpl'][m][:,1]
    v-=Q@(Q.T@v)
    threshold=scale*inv
    # Minimize 1/2 ||soft(v-Q t,threshold)||^2. A numerical optimizer is used for design only.
    t=np.zeros(Q.shape[1])
    for it in range(70):
        r=v-Q@t;s=soft(r,threshold);g=Q.T@s;val=.5*(s@s)
        if np.max(abs(g))<1.e-10:break
        rows=Q[abs(r)>threshold]
        delta=np.linalg.lstsq(rows.T@rows+1.e-11*np.eye(len(g)),g,rcond=None)[0]
        f=1.
        for _ in range(40):
            e=soft(v-Q@(t+f*delta),threshold)
            if .5*(e@e)<=val-1.e-4*f*g@delta+1.e-15:break
            f*=.5
        t+=f*delta
    s=soft(v-Q@t,threshold)
    # Independently ensure exact nuisance orthogonality to floating accuracy.
    s-=Q@(Q.T@s)
    c=np.zeros_like(W);p=inv*s;c[m]=p/np.linalg.norm(p)
    assert np.linalg.norm(c[m]@X)<1.e-8
    return c
