"""Fixed comparator after deleting all radial sidebands of order at least 3.
This checks particular non-Kerr means. It performs no fit or optimization.
"""
from read_joint import *
import math
from scipy.special import ndtri
pars={1:[.000301,0.,.0009803,-.008509,.0234126,-.0487492],
      2:[.0004726,0.,.0011874,-.0103233,.018628,-.0384314]}
def run(job):
    s=Joint(job); z=s.data
    amp=np.sqrt(s.W);active=s.mask
    rho=np.linalg.norm(amp[active]);n=z['J'][:,0]
    low=n<=2
    fraction=np.sum((amp*active)[:,low]**2)/rho**2
    u=z['contrast']; assert abs(np.linalg.norm(u)-1)<1.e-10
    assert np.array_equal(s.mask[:,low],(s.W>0)[:,low])
    alpha,beta=-.04,-.89
    C=s.static(alpha,beta);assert C>1.0515
    v,r=s.phase(alpha,beta,0.)
    rad=math.sqrt(np.sum((s.wave[active])**2))
    assert rad<.028
    rows=[]
    for k,t in pars.items():
        jj=z['J'];ang=t[:3];tau,dm,dq=t[3:]
        angle=(jj@ang)[None,:]+tau*z['F']+dm*z['X'][:,:,3]+dq*z['X'][:,:,4]
        sub=active&(n<=k)[None,:]
        y=amp[sub]*np.expm1(1j*(angle[sub]+v[sub]))
        d=np.linalg.norm(y)
        orbit=np.linalg.norm(amp[sub]*r[sub]);assert orbit<.005
        # Unit gain; the reserved wave and deterministic errors enter in the mean.
        # Two displacements of length .95 in opposite directions in the global error ball.
        assert d>1.9 and .95+rad<1.
        direction=y/d
        explicit=np.linalg.norm(y-1.90*direction)
        assert abs(explicit-(d-1.90))<1.e-11
        clean=d+rad+orbit
        robust=explicit+rad+orbit
        unit=lambda r:ndtr(ndtri(.05)+r)
        rows.append(dict(job=job,max_n=k,coords=int(sub.sum()),rho=np.linalg.norm(amp[sub]),
                        power_fraction=np.sum(amp[sub]**2)/rho**2,contrast_fraction=np.sum(u[sub]**2),
                        C=C,d=d,phase_error=orbit,ray_bound=rad,unit_upper=unit(clean),
                        low_gain_upper=unit(.95*clean),robust_unit_upper=unit(robust),robust_low_upper=unit(.95*robust)))
        print(job,k,'phase distance',d,'simple',unit(clean),'with budget at low gain',unit(.95*robust))
    assert fraction>.9614 and np.sum(u[:,~low]**2)>.668
    assert rows[0]['unit_upper']<.821 and rows[1]['robust_low_upper']<.84
    return rows
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    export('sidebands',run('reference')+run('dense'))
