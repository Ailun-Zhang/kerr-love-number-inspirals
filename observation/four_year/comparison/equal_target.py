"""Compare two waveforms with identical complex static return in the paper's finite model.
Run with Python 3.12 + scipy,numpy. This uses the adjacent response tables.
This is a diagnostic of the compressed phase model, not a separate orbital calculation.
"""
from pathlib import Path
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k]="1"
import json
import numpy as np
from scipy.optimize import minimize_scalar,brentq
from scipy.special import ndtri,ndtr
from scipy.stats import ncx2
here=Path(__file__).resolve().parent
data=here.parent/'response'/'data'
def read(key):
    return json.loads((data/(key+'.json')).read_text(encoding='utf-8'))
K=np.exp(-1j*(1.6+2*np.log(.6)))*np.prod([(-.5+1j*j*3/16)/(-.5-1j*j*3/16) for j in [1,2]])
evidence=read('evidence')
q=np.array(evidence['static']['q'])
ts=np.array(evidence['static']['t'])
def response(p):
    return np.sinc(p/(2*np.pi))**6*np.sum(q*np.exp(1j*p*ts))
p0=-.5
r=abs(response(p0))
d=2*np.angle(np.conj(response(p0)))+60*np.pi
assert 150<=d<=250 and abs(r*np.exp(-.5j*d)-response(-.5))<1e-14
z=K*response(p0)
C=lambda x:(1-abs(x)**2)/abs(1+x)**2
print(f'One return at delay {d:.12f}, mass {r:.12f}. Same zeta = {z}, C = {C(z):.12f}, {C(-z):.12f}')
print(f'At p = -0.375, |smooth|={abs(response(-.375)):.12f}, |single|={r:.12f}')
# Compare a pair with the same center and static return. An optional central tap
# makes the total variation match the smooth envelope (with numerical quadrature).
from scipy.interpolate import BSpline
from scipy.integrate import quad
B6=BSpline.basis_element(np.arange(-3,4),extrapolate=False)
TV,TVerr=quad(lambda x:abs(q@np.nan_to_num(B6(x-ts))),151,249,points=np.arange(151,250),limit=700,epsabs=1.e-12,epsrel=1.e-12)
g=response(p0)*np.exp(100j)
diff=g.imag/np.sin(.25)
b=TV-diff
def taps(b):
    ss=(g.real-b)/np.cos(.25)
    return np.array([.5*(ss+diff),b,.5*(ss-diff)])
def signal(weights,p):
    return weights@np.exp(1j*p*np.array([199.5,200.,200.5]))
print('smooth TV',TV,'estimated quadrature error',TVerr)
for bt in [0.,b]:
    print('q[199.5,200,200.5]',taps(bt).tolist(),'TV',abs(taps(bt)).sum(),'hat_mu(-.375) amplitude',abs(signal(taps(bt),-.375)))
    assert abs(signal(taps(bt),p0)-response(p0))<1.e-13
def paired(job,weights):
    lag=read('lag_'+job)
    X=np.zeros((501,3,2,6))
    with np.load(data/f'lag_{job}.npz',allow_pickle=False) as pack:
        for row in lag['transfer']:
            key=row['key']; j=row['j']; a=row['a']
            convolution=np.polynomial.polynomial.polypow(weights/.1,j)
            T=199.5+.5*np.arange(2*j+1)/j
            gamma=np.zeros(465)
            for t_i,coeff in zip(T,convolution):
                u=(t_i-lag['delay_origin'])/lag['delay_step']
                idx=int(u)+np.arange(-7,9)
                L=np.array([np.prod((u-idx[idx!=k])/(k-idx[idx!=k])) for k in idx])
                assert abs(L.sum()-1)<1.e-11
                gamma[idx]+=coeff*L*(t_i/251)**(2*a)
            rowvalue=(pack[key+'_left'].T@((pack[key+'_right']*row['quantum'])@gamma)).reshape(501,3)
            X[:,:,0,a]+=rowvalue
            X[:,:,1,a]+=(-1)**j*rowvalue
    return X
def profile(w,omega,delta):
    # D^2(t)=2 sum_h (W_h-|sum_i W_ih exp[i(delta_ih+omega_ih t)]|).
    # Equally spaced grid first, then refine every viable segment. By linear
    # interpolation of exp(i omega t), the squared distance in a cell is
    # >= min of its endpoints minus sum(W omega^2) * (width/2)^2.
    om=omega-(omega*w).sum(axis=0)/w.sum(axis=0)
    speed2=(om**2*w).sum()
    v=w*np.exp(1j*delta)
    def score(t):
        return np.maximum(0,2*(w.sum()-abs((v[None,:,:]*np.exp(1j*np.asarray(t)[:,None,None]*om[None,:,:])).sum(axis=1)).sum(axis=1)))
    edges=np.linspace(-100,100,1025)
    val=np.concatenate([score(t) for t in np.array_split(edges,40)])
    h=edges[1]-edges[0]
    ilo=np.argmin(val); up=val[ilo]; t0=edges[ilo]
    left,right,vl,vr=edges[:-1],edges[1:],val[:-1],val[1:]
    while True:
        low=np.minimum(vl,vr)-speed2*(h/2)**2
        assert min(low)<up+1.e-9
        if up-min(low)<1e-9:break
        mask=low<=up+1.e-10
        L,R,V,U=(a[mask] for a in (left,right,vl,vr))
        mid=(L+R)*.5
        vm=score(mid)
        k=vm.argmin()
        if vm[k]<up:up=vm[k];t0=mid[k]
        left,right,vl,vr=np.r_[L,mid],np.r_[mid,R],np.r_[V,vm],np.r_[vm,U]
        h*=.5
    return np.sqrt(up),t0,np.sqrt(score([0])[0])

group={}
for job in ('reference','dense'):
    with np.load(data/f'modes_{job}.npz',allow_pickle=False) as raw:
        J=raw['active']; W=raw['per_mission'].sum(axis=0); Kall=raw['nominal']
        om=raw['omega']@J.T;days=raw['days']
        if job=='reference':
            out={'days':days,'rho2':Kall.sum(axis=1)}
        for name,X in [('three',paired(job,taps(b))),('smooth',raw['smooth'])]:
            h=X[:,:,0,:].sum(axis=2)
            delta=h@J.T
            d2=W*(2*np.sin(delta/2))**2
            if job=='reference':
                out[name]=d2.sum(axis=1)
                out['phase_'+name]=delta[:,0]
            dp,t,df=profile(W,om,delta)
            group[job+'_'+name]=dict(profiled_d8=dp,optimal_offset=t,d8=np.sqrt(d2.sum()),
                amp=np.sqrt(W.sum(axis=0)).tolist(),dist=np.sqrt(d2.sum(axis=0)).tolist(),
                late=d2[days<=90].sum()/d2.sum(),range002=np.ptp(delta[W[:,0]>0,0]))
group['taps']=taps(b).tolist();group['variation']=float(TV)
print([(k,group[k]['profiled_d8'])for k in group if k.startswith(('reference','dense'))])
