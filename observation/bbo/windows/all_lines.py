"""Fourteen-day all-line counterexample for the prescribed complex Gaussian readout.
Run python -B all_lines.py (Python 3.12, NumPy and SciPy). No search.
All archived carrier labels are read, including those below amplitude 12.
Bounded additive errors are independent choices for the two hypotheses.
"""
import math, json, os
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[1]
# Each row is (alpha, beta, theta_r, theta_k, theta_phi, clock,
#                 delta e, delta cos(i), delta ln(M), delta ln(q)).
# The last four entries are phase-tangent coordinates measured in ppm.
# Spin, intergrid fraction and all Kerr offsets stay at their reference values.
P05=np.array([
 [ .02, .96,-.001351,-.003164,-.003684, .032650,-.014114, .043487, .011137, .061476],
 [-.02,-.90, .001254, .002946, .003435,-.030400, .012815,-.039932,-.009033,-.055914]])
P10=np.array([
 [ .02, .96,-.001473,-.003392,-.003945, .034850,-.013241, .049980, .017384, .050983],
 [-.02,-.90, .001340, .003096, .003608,-.031848, .012003,-.044386,-.013549,-.047451]])
def load(root,f):
    with np.load(root/(f+'.npz'),allow_pickle=False) as raw:return dict(raw)
def strip(s,e,d):
    # Equal alternative mixture has density ratio proportional to cosh(s*x).
    size=ndtr(ndtri(.05)+d)
    t=brentq(lambda x:ndtr(x-s)-ndtr(-x-s)-size,0.,20.,xtol=1.e-15,rtol=1.e-15)
    return ndtr(ndtri(2*ndtr(t)-1)+e)
def phase(o,a,b):
    # lambda=1. The homogeneous coefficients below carry the binomial factor
    # through the recurrence v_i <- b v_i + a v_(i+1).
    pol=o['pol'].sum(axis=-1)
    assert pol.shape==(501,3,44) and (o['J0'],o['K0'])==(8,8)
    start=0;v=np.zeros((501,3))
    for j in range(1,9):
        u=pol[:,:,start:start+j+1];start+=j+1
        for _ in range(j):u=b*u[:,:,:-1]+a*u[:,:,1:]
        v+=u[:,:,0]
    return v
def static(o,a,b):
    p=-.5; k=3/16
    H=np.exp(-1j*(1.6+2*np.log(.6)))*np.prod([(p+1j*j*k)/(p-1j*j*k)for j in (1,2)])
    q=np.array([a,b])@o['coeff']
    assert abs(a)+abs(b)<=1. and abs(q).sum()<.1
    z=H*np.sinc(p/(2*np.pi))**6*(q@np.exp(1j*p*o['delays']))
    assert abs(z-np.array([a,b])@o['zeta'])<1e-13
    return float(((1-z)/(1+z)).real)
def bounds_for_gain(gain,half,mid,Dneg,err):
    # For the b=1 test displace Kerr by .999 and the negative alternative
    # by .820 along opposite nominal difference directions. Leave .180 for
    # direct and orbit effects. This is a legal pair, not an optimality claim.
    assert Dneg>1.819 and err<.180
    dist=gain*(Dneg-1.819+err)
    return dict(gain=gain,no_extra=strip(gain*half,gain*mid,gain*err),
                b1_distance=dist,b1=ndtr(ndtri(.05)+dist))
def prepare(root,key):
    o=load(root,'joint/joint_'+key)
    t=load(root,'overlap/carrier_'+key)
    ds=load(root,'joint/stress_'+key)
    H=load(root,'signals/receiver_'+key)
    J=t['J'];mu=float(t['mu']);q=float(t['q']);M=mu/q
    assert len(J)=={'reference':2051,'dense':2120}[key]
    assert int(ds['direct_count'])=={'reference':1741,'dense':2023}[key]
    assert np.array_equal(J,H['J']) and np.array_equal(o['coeff'],H['q']) and np.array_equal(o['delays'],H['t'])
    assert abs(q-3e-5)<1.e-15 and abs(mu-1.4*(1+.203635740014))<1.e-11
    assert np.array_equal(t['omega'],o['omega']) and np.array_equal(t['A'],o['raw_A'])
    # Detector masses in solar masses, elapsed time and exposure in seconds.
    ms=4.925490947641267e-6;dl=3.0856775814913673e25/299792458.
    days=(t['time'][-1]-t['time'])*(M*ms/q)/86400
    assert np.max(abs(days-o['days']*mu/30))<1.e-9
    late=days<=14.
    assert np.flatnonzero(late)[0]==171 and days[170]>14.03 and days[171]<13.9
    # All eligible nonzero powers from the same 38 input knots at all 501 epochs.
    intensity=PchipInterpolator(t['knots'],t['power'])(t['u']).clip(0,None)
    hz=abs(t['omega']@J.T)/(2*np.pi*M*ms)
    f=hz.clip(.05,10.)
    S=(5/8)*(2.e-49*f**2+4.58e-49+1.26e-51*f**-4)
    W=(mu*ms/dl)**2*(M/1.e6)*t['dt'][:,None]*intensity/S
    W[(hz<.05)|(hz>10.)]=0.
    i=np.array([np.flatnonzero((J==j).all(1)).item() for j in o['J']])
    assert np.max(abs(W[:,i]-o['W'])/(1+o['W']))<5e-12
    # Independently check full-label power at the archive's .20 Hz gate.
    w20=W*(hz>=.20)
    assert np.count_nonzero(w20)==len(H['weights'])
    assert np.max(abs(w20[tuple(H['id'])]-H['weights'])/(1+H['weights']))<2e-11
    # Input per-epoch sum of absolute direct-wave radii over ALL retained
    # scattering labels at .05 Hz. It bounds the Euclidean norm in a resolved
    # complex epoch and remains a bound after dropping frequencies below .10.
    ds0=ds['direct_sum']
    assert np.all(ds0>=0.) and np.all(ds0>=o['direct'].sum(axis=1)-1.e-13)
    rad=o['loss']+o['section']+o['trunc']
    assert rad.shape==(501,3) and rad.min()>=0
    return o,t,days,hz,W,ds0,rad
def calculate(core,cut,rows):
    o,t,days,hz,W0,direct_sum,rad=core
    W=W0*(hz>=cut);J=t['J'];late=days<=14.
    m=(W>0)&late[:,None]
    i,h=np.nonzero(m)
    fullrho=np.sqrt(W.sum())
    localrho=np.sqrt(W[m].sum())
    sc=fullrho/localrho
    a=sc*np.sqrt(W[m])
    # Direct-only channels may be added, with the same total direct budget.
    ray=sc*np.linalg.norm(direct_sum[late])
    orbit=np.linalg.norm(a*np.einsum('ij,ij->i',rad[i],abs(J[h])))
    err=ray+orbit
    states=[];C=[]
    for row in rows:
        a1,b1=row[:2]
        C.append(static(o,a1,b1))
        angles=row[2:5];clock=row[5];labels=np.insert(row[6:],2,0.)
        assert abs(clock)<.04 and np.max(abs(labels))<.07 and max(abs(angles))<.005
        # Common physical angular offsets link the phase constants of all lines.
        x=phase(o,a1,b1)+angles+clock*t['omega']+t['A']@labels
        th=np.einsum('ij,ij->i',x[i],J[h])
        states.append(a*np.expm1(1j*th))
    assert C[0]+.00063<.95 and C[1]-.00063>1.05
    p,n=states
    pnorm=np.linalg.norm(p);nnorm=np.linalg.norm(n)
    half=np.linalg.norm(p-n)/2;center=np.linalg.norm(p+n)/2
    # Check the explicit opposite shifts on the nominal negative witness.
    v=n/nnorm
    assert abs(np.linalg.norm((n-.820*v)-(.999*v))-(nnorm-1.819))<2e-12
    # Outward constants, valid on each grid separately.
    if cut==.05:
        bound=(2.552,.117,2.472,.179)
        assert ray<.176 and orbit<.003 and localrho**2/fullrho**2>.93545
        tol=(.761,.209,.699,.197)
    else:
        bound=(2.081,.096,2.016,.174)
        assert ray<.172 and orbit<.002 and localrho**2/fullrho**2>.9878
        tol=(.513,.102,.447,.099)
    assert all(x<y for x,y in zip((half,center,nnorm,err),bound))
    c1=bounds_for_gain(1.,*bound);c2=bounds_for_gain(.95,*bound)
    assert all(x<y for x,y in zip((c1['no_extra'],c1['b1'],c2['no_extra'],c2['b1']),tol))
    return dict(cut=cut,rounded_constants=bound,rounded_nominal=c1,rounded_minimum_gain=c2,C=C,labels=len(J),live_labels=int(m.any(axis=0).sum()),cells=len(i),
           fullrho=fullrho,localrho=localrho,share=(localrho/fullrho)**2,rescale=sc,
           dplus=pnorm,dminus=nnorm,half=half,mid=center,ray=ray,orbit=orbit,err=err,
           nominal=bounds_for_gain(1.,half,center,nnorm,err),
           minimum_gain=bounds_for_gain(.95,half,center,nnorm,err))
def main():
    out={}
    for key in ('reference','dense'):
        core=prepare(ROOT,key)
        out[key]=[calculate(core,.05,P05),calculate(core,.10,P10)]
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep Python assertions enabled.')
    main()
