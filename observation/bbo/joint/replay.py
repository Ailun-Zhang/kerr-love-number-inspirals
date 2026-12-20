"""Two smooth profiles in one calibrated BBO receiver. All arrays use (501,11) epoch-major order."""
import os,sys,csv,hashlib
from pathlib import Path
for k in ('MKL_NUM_THREADS','NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
import math
from math import comb
from itertools import product
import numpy as np
here=Path(__file__).resolve().parent
def table(path,rows):
    with path.open('w',encoding='utf8',newline='')as f:
        wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
def basis(pair,n):
    a,b=pair
    return np.array([comb(j,i)*a**i*b**(j-i)for j in range(1,n+1)for i in range(j+1)])
def simplex(n):
    rows=[];val=[]
    for x,y in product((-1,1),repeat=2):
        zone=[]
        for i in range(n+1):
            for j in range(n+1-i):
                row=[x**r*y**(d-r)*comb(i,r)*comb(j,d-r)/comb(n,d)
                     for d in range(1,n+1)for r in range(d+1)]
                rows.append(row);zone.append(row);val.append((x*i/n,y*j/n))
        for a,b in ((.17,.62),(.5,.5),(.03,.04),(.0,.0),(.95,.01)):
            wt=np.array([comb(n,i)*comb(n-i,j)*a**i*b**j*(1.-a-b)**(n-i-j)
                         for i in range(n+1)for j in range(n+1-i)])
            assert abs(wt.sum()-1.)<1.e-13
            assert np.max(abs(wt@zone-basis((x*a,y*b),n)))<1.e-13
    return np.array(rows),np.array(val)
def controls(p):
    n=int(p['J0']);k=int(p['K0'])-1
    A,X=simplex(n)
    B=np.array([[comb(q,r)/comb(k,r)for r in range(k+1)]for q in range(k+1)])
    poly=(A@p['pol']@B.T).reshape(501,3,-1)
    return poly,np.repeat(X,k+1,axis=0),np.tile(np.linspace(0.,1.,k+1),len(X))
def direct(z):
    H=z['p'];t=z['coeff'];R=float(z['R']);V=max(abs(t).sum(axis=1))
    assert V<.1 and R<1.00621
    eta=abs(np.polynomial.polynomial.polyval(np.exp(2j*H),t.T))*np.sinc(H/(2*np.pi))**6
    B=lambda x:x/(1.-x*R)
    ex=abs(z['rate'])*(238.*49.+49.**2/2)*V*(1.+R*V)/(1.-R*V)**3
    result=np.sqrt(z['U_direct'])*np.minimum(B(V),B(eta.max(axis=0))+ex)
    assert abs(result-z['direct']).max()<1.e-13
    return result
def phase_fit(z,w,c):
    m=w>0;v=np.sqrt(w[m])
    ii=np.where(m)[1];lab=np.unique(ii)
    X=np.column_stack([(ii==h).astype(float)for h in lab])
    L=np.column_stack((X,z['F'][m],z['D'][m],z['X'][m],z['tmpl'][m]@np.array([1.,-1.])))
    H=L*v[:,None];S=v[:,None]*z['tmpl'][m]
    if c is None:
        scale=np.linalg.norm(H,axis=0)
        if min(scale)<=0 or len(v)<=len(scale):raise ValueError('Insufficient independent coordinates')
        Q,R=np.linalg.qr(H/scale,mode='reduced')
        if min(abs(R.diagonal()))<1.e-10:raise ValueError('Nuisance design rank deficient')
        g=S[:,1]-Q@(Q.T@S[:,1])
        c=np.zeros_like(w);c[m]=g/np.linalg.norm(g)
    else:
        c=np.asarray(c,dtype=float)
        if c.shape!=w.shape or not np.isfinite(c).all():raise ValueError('Invalid contrast array')
    if abs(np.linalg.norm(c)-1.)>1.e-9 or np.linalg.norm(c[~m])>1.e-11:raise ValueError('Contrast must be unit, supported on effective mask')
    if np.linalg.norm(c[m]@H)>1.e-7:raise ValueError('Contrast fails nuisance or equal-response constraints')
    d=c[m]@S
    if d.min()<=0 or np.ptp(d)>1.e-7:raise ValueError('Expected a positive common template response')
    return c,float(d.mean())
class Joint:
    def __init__(self,job='reference'):
        if job not in ('reference','dense'):raise ValueError('Use reference or dense')
        self.job=job
        self.data=z=dict(np.load(here/f'joint_{job}.npz',allow_pickle=False))
        self.J=z['J'];self.W=z['W'];self.mask=z['mask']
        assert np.array_equal(self.mask,self.W>=144.)and self.mask.sum()==3598
        assert np.array_equal(self.J,np.array([(n,0,m)for m in (2,3) for n in range(8-m)]))
        assert np.array_equal(z['delays'],np.arange(154.,285.,2.))
        assert abs(z['coeff'][0,47:]).max()==0 and abs(z['coeff'][1,:19]).max()==0
        p=-.5;k=3./16.
        hz=np.prod([(p+1j*a*k)/(p-1j*a*k)for a in (1,2)])
        ph=np.exp(-1j*(1.6+2.*np.log(.6)))
        self.zeta=hz*ph*np.sinc(.25/np.pi)**6*(z['coeff']@np.exp(-.5j*z['delays']))
        assert np.max(abs(self.zeta-z['zeta']))<1.e-13 and abs(np.diff(self.zeta)[0])<1.e-13
        self.ctrl,self.coef,self.lam=controls(z)
        self.E={k:z[k]@abs(self.J.T)for k in ('loss','section','trunc')}
        self.rad=sum(self.E.values());self.wave=direct(z)
        self.rows=[]
    def weights(self,cut=1.,kind='epoch'):
        """Return absolute effective powers for the supplied rectangular-cell contraction."""
        z=self.data;i=np.flatnonzero(z['gram_cutoff']==cut)
        if len(i)!=1 or kind not in ('epoch','pair'):raise ValueError('Unknown Gram option')
        f=z['gram_'+kind][i[0]]
        if f.ndim==1:f=f[:,None]
        return self.W*self.mask*np.clip(f,0.,1.)
    def static(self,alpha,beta):
        x=self.zeta@np.array([alpha,beta])
        return (1.-abs(x)**2)/abs(1.+x)**2
    def phase(self,alpha,beta,lam):
        """Reduced orbital phase and absolute error radius in radians for every time and line."""
        if abs(alpha)+abs(beta)>1.+1.e-14 or not(0.<=lam<=1.):raise ValueError('Parameters outside certified domain')
        z=self.data
        f=(z['pol']@(lam**np.arange(int(z['K0']))))@basis((alpha,beta),int(z['J0']))
        return f@self.J.T,self.rad.copy()
    def certify(self,W=None,contrast=None,b=1.,clip=5.55,gain=.95,ppm=10.,local=None):
        """W is an absolute contracted power table. The amplitude cut is reapplied.
        If omitted, contrast is recomputed by QR. local is a separate additive radius per row.
        The global error has Euclidean norm <= b times gain. local is in the same relative units.
        """
        z=self.data;J=self.J;S=z['tmpl'];F=z['F'];D=z['D'];X=z['X']
        if W is None:W=self.W
        W=np.asarray(W,dtype=float)
        if W.shape!=self.W.shape or not np.isfinite(W).all()or np.min(W)<0. or np.any(W>self.W*(1.+1.e-11)+1.e-12):
            raise ValueError('W must have shape (501,11) and lie between zero and the reference powers')
        w=np.where((W>=144.)&self.mask,W,0.)
        if b<0 or clip<=0 or gain<=0 or ppm<0:raise ValueError('Invalid uncertainty parameters')
        m=w>0;a=np.sqrt(w)
        loc=np.zeros_like(W)if local is None else np.asarray(local,dtype=float)
        if loc.shape!=W.shape or not np.isfinite(loc).all()or np.min(loc)<0:raise ValueError('Invalid local radii')
        if not m.any()or np.min(a[m]-b-loc[m])<=clip/gain:raise ValueError('Angular denominator too small on retained rows')
        c,d=phase_fit(z,w,contrast)
        self.contrast=c;self.active=m;self.rows=[]
        n=int(m.sum());pairs=n-int(m.any(axis=0).sum())
        s=np.zeros(self.ctrl.shape[-1]);raw=s.copy();center=s.copy()
        remscore=np.sum(abs(c)*a*self.rad)
        cost=lambda x:np.linalg.norm(a*x)
        eta=np.zeros_like(w)
        dev=np.zeros_like(w)
        eta[m]=np.arcsin((b+loc[m])/a[m])
        dev[m]=np.arcsin(clip/(gain*(a[m]-b-loc[m])))
        # Per-row deterministic costs add over the independent box, then the global ball.
        bias0=a[m]*np.arcsin(loc[m]/a[m])
        bias=float(abs(c[m])@bias0+np.linalg.norm(c[m]*(a[m]*eta[m]-bias0)))
        sd=np.linalg.norm(c[m]*a[m]*dev[m]/clip)
        for h in range(len(J)):
            ix=np.flatnonzero(m[:,h])
            if not len(ix):continue
            p=a[ix,h];u=c[ix,h];e=self.rad[ix,h]
            actual=J[h]@self.ctrl[ix]
            err=actual-S[ix,h]@self.coef.T
            raw+=(p*p)@(err*err)
            cen=err-np.average(err,axis=0,weights=p*p)
            center+=(p*p)@(cen*cen)
            s+=(p*u)@err
            dy=np.max(abs(np.diff(actual,axis=0)),axis=1)+e[:-1]+e[1:]
            de=np.max(abs(np.diff(err,axis=0)),axis=1)+e[:-1]+e[1:]
            nominal=np.max(abs(np.diff(S[ix,h],axis=0)),axis=1)
            kinematic=50*abs(np.diff(F[ix,h]))+.5*abs(np.diff(D[ix,h]))+ppm*abs(np.diff(X[ix,h],axis=0)).sum(axis=1)
            noise=eta[ix,h]+dev[ix,h]
            joint=kinematic+noise[1:]+noise[:-1]+dy
            separate=kinematic+noise[1:]+noise[:-1]+de+nominal
            nodes=abs(err).max(axis=1)+e
            for t,i in enumerate(ix):
                self.rows.append(dict(epoch=int(i),h=h,label=''.join(str(int(x))for x in J[h]),amp=p[t],score_unit=u[t],
                    node_error=nodes[t],prev=int(ix[t-1])if t else -1,
                    residual_step=de[t-1]if t else 0.,actual_step=dy[t-1]if t else 0.,
                    template_step=nominal[t-1]if t else 0.,other_step=kinematic[t-1]if t else 0.,
                    angle_step=(noise[t]+noise[t-1])if t else 0.,
                    joint=joint[t-1]if t else 0.,separate=separate[t-1]if t else 0.))
        peak=lambda key:max(self.rows,key=lambda x:x[key])
        bound=lambda key:float(peak(key)[key])
        def point(key):
            q=peak(key);return f"{q['label']}/{q['prev']}-{q['epoch']}"
        direct=np.linalg.norm(self.wave[m]*np.sqrt(w[m]/self.W[m]))
        risk=n*math.erfc(clip/math.sqrt(2.))
        return dict(job=self.job,b=b,clip=clip,gain=gain,ppm=ppm,n=n,pairs=pairs,rho=np.linalg.norm(a),d=d,
                   direct=direct,raw=math.sqrt(raw.max())+cost(self.rad),centered=math.sqrt(center.max())+cost(self.rad),
                   score_poly=abs(s).max(),score_remainder=remscore,max_score=abs(s).max()+remscore,
                   max_node=bound('node_error'),max_increment=bound('residual_step'),actual_increment=bound('actual_step'),
                   lift_separate=bound('separate'),lift_joint=bound('joint'),lift_ok=bool(bound('separate')<np.pi),
                   peak=point('separate'),peak_step=point('residual_step'),pbad=risk,angular_bias=bias,sigma=sd)
    def spot(self):
        z=self.data;J=self.J
        n=0;raw=0.;worst=0.
        for i,l in enumerate(z['sweep']):
            for j,(alpha,beta)in enumerate(z['pair']):
                ph,e=self.phase(alpha,beta,l)
                reg=z['registered'][i,:,:,j]@J.T
                assert np.max(abs(ph-reg)-e)<1.e-9
                if (alpha,beta)==(-.5,.5)and l==1.:
                    err=reg-z['tmpl']@np.array([alpha,beta]);wt=np.sqrt(self.W)*self.mask
                    raw=np.linalg.norm(wt*err)
                    worst=abs(np.sum(z['contrast']*wt*err))
                n+=1
        assert 33.43<raw<33.44 and worst<.00337
        return n,raw,worst
