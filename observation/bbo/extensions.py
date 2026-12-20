"""Cross-table links, carrier weights and the limited higher-m emitted-carrier check."""
import os,sys
for v in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[v]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import numpy as np
import json,csv,math
from scipy.integrate import quad
from scipy.interpolate import BSpline
from scipy.optimize import brentq
from scipy.special import ndtr,ndtri
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'overlap'))
from check import load,power
def pair(odd,even,radius=.017):
    p=ndtr(ndtri(.05)+radius)
    v=brentq(lambda x:ndtr(x-odd)-ndtr(-x-odd)-p,0.,10.,xtol=1.e-14)
    return ndtr(ndtri(2*ndtr(v)-1)+even)
def cross(job):
    x=dict(np.load(ROOT/'signals'/f'receiver_{job}.npz'))
    q=dict(np.load(ROOT/'joint'/f'joint_{job}.npz'))
    c=dict(np.load(ROOT/'meter'/f'challenge_{job}.npz'))
    s=dict(np.load(ROOT/'meter'/f'receiver_{job}.npz'))
    with np.load(ROOT/'meter'/'continuous'/f'continuous_{job}.npz') as z:
        for key in ('template','J','rms','fixed','F','D','X','taps','drives'):
            assert np.allclose(z[key],s[key],atol=2.e-12,rtol=2.e-12),key
    assert np.array_equal(x['J'],np.load(ROOT/'overlap'/f'carrier_{job}.npz')['J'])
    assert np.array_equal(x['t'],q['delays']) and np.array_equal(s['J'],c['J'])
    assert np.array_equal(x['q'],q['coeff']) and np.array_equal(x['q'],c['coef'])
    assert np.array_equal(x['q'][0,:47],s['taps'])
    assert abs(x['Z'][0]-x['Z'][1])<1.e-13
    assert max(abs(x['q']).sum(1))<.09992
    # Independently re-integrate the absolute value of the two spline profiles.
    spline=BSpline.basis_element(np.arange(-3,4),extrapolate=False)
    for j in range(2):
        taps=x['q'][j];t=x['t'];active=t[taps!=0.]
        assert (active.min()-3,active.max()+3)==[(151.,249.),(189.,287.)][j]
        calc,err=quad(lambda y:abs(taps@np.nan_to_num(spline(y-t))),151,287,points=np.arange(152,287),limit=1000,
                      epsabs=1.e-11,epsrel=1.e-10)
        assert err<1.e-8 and abs(calc-x['TV'][j])<1.e-8
    # Dynamic signs and endpoints in both reduced line lists.
    for k,name in [('angle','response'),('corrected','corrected')]:
        assert np.max(abs(x[k]@s['J'].T-c[name]))<1.e-11
    y=(x['corrected'][:,0]-x['corrected'][:,1]).sum(0)/4
    mix=np.einsum('qij,kj->ikq',y,q['J'])
    assert np.max(abs(mix-q['tmpl']))<1.e-12
    assert np.array_equal(s['columns'],['e','cosi','chi','lnM','lnq'])
    assert np.allclose(q['X'],np.einsum('ijl,kj->ikl',q['raw_A'],q['J']),rtol=1.e-11,atol=2.e-12)
    # Moment bound uses a box width-independent absolute bound |lag|<=t_l+3.
    m1=max(abs(x['q'])@(x['t']+3.))
    eps=1.e-5*(1.042*m1+19*.09992)
    static_pad=2*eps/((1-.0270001)*(1-.0270001-eps))
    assert static_pad<.00063
    # Original .20 exposure table checked against the full archived carrier arrays.
    u=load(job)
    W20=power(u.track,u.J,u.track.knots,u.track.power,.20)
    ij=np.where(W20>0.)
    assert np.array_equal(x['id'],np.array(ij))
    assert np.allclose(W20[ij],x['weights'],rtol=1.e-10,atol=1.e-11)
    pick=lambda J:np.array([np.flatnonzero(np.all(u.J==row,axis=1))[0] for row in J])
    assert np.allclose(W20[:,pick(s['J'])],s['rms'],rtol=1.e-10,atol=1.e-9)
    assert np.allclose(u.W[:,pick(q['J'])],q['W'],rtol=1.e-10,atol=1.e-9)
    assert np.array_equal(q['mask'],q['W']>=144)
    return dict(job=job,lines=len(u.J),positive20=len(ij[0]),selected20=int(np.sum(s['rms']>=144)),
        selected05=int(q['mask'].sum()),zeta_difference=float(abs(x['Z'][0]-x['Z'][1])),static_pad_bound=static_pad,
        nominal_upper=pair(1.519,.066))
def high():
    with (ROOT/'tables'/'high_m.csv').open(encoding='utf8') as f:
        rows=[r for r in csv.DictReader(f) if float(r['cut'])==.2 and int(r['m'])>=9]
    logs=json.loads((ROOT/'tables'/'high_results.json').read_bytes())
    quoted=next(x for x in logs if x['cut']==.2)['high'][2]
    assert [int(x['m']) for x in rows]==list(range(9,19))
    assert np.allclose([np.linalg.norm([float(x[k]) for x in rows])for k in ['rho18','dplus','dminus','s','e']],quoted)
    assert quoted[-2]<.570 and quoted[-1]<.031
    # Directly use the same deterministic rounded shifts as full_alternative.py.
    # The upstream summary used more digits of the fitted shifts.
    A=np.load(ROOT/'signals'/'receiver_reference.npz')
    U=load('reference');raw=np.load(ROOT/'overlap'/'high_m.npz')
    J=raw['J'];assert len(J)==17550 and raw['m8_error']<1.e-7
    dt=np.array([[-.00102110,-.00205813,-.00243786,.02146211],[.00108691,.00218758,.00259058,-.02281478]])
    v=A['angle'][0,:,1]
    phi=v+dt[:,None,:3]+dt[:,3,None,None]*U.track.omega
    out=np.zeros(3)
    for k in range(0,len(J),512):
        sl=slice(k,min(k+512,len(J)))
        w=power(U.track,J[sl],raw['knots'],raw['power'][:,sl],.20)
        g,h=np.sqrt(w)*np.expm1(1j*(phi@J[sl].T))
        out+=[w.sum(),np.sum(abs((g-h)/2)**2),np.sum(abs((g+h)/2)**2)]
    rho,s,e=np.sqrt(out)
    assert abs(rho-quoted[0])<1.e-6 and s<.570 and e<.031
    full=pair(np.hypot(1.519,.570),np.hypot(.066,.031))
    assert full<.210
    return dict(job='reference',rho=rho,odd=s,even=e,rounded_upper=full)
