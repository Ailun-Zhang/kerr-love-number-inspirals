"""Fixed-witness check for the last two weeks of the 82-day decihertz record.
Run python -B selected_lines.py from this directory.
The verifier reads the reduced finite calibration only. No fit or sampling.
"""
import math,json
from pathlib import Path
import numpy as np
from scipy.special import ndtri,ndtr
from scipy.optimize import brentq
from math import comb
WITNESSES=[
    # alpha,beta; radial and azimuthal initial angles, clock in M, and phase tangents
    # in ppm (final eccentricity, cosine inclination, spin, ln M, ln q).
    (.02,.96, -.00385248,-.00994039, .08657145,-.01588109, .18160462,0., .12773789,-.05399495),
    (-.02,-.90, .00344619,.00891831,-.07765833, .01435691,-.16099795,0.,-.11124696,.04535420)]
DAY_SCALE=1.4*(1.+.203635740014)/30.
def read(key):
    path=Path(__file__).resolve().parents[1]/'joint'/('joint_'+key+'.npz')
    with np.load(path,allow_pickle=False)as j:return dict(j)
def cap(s,center,err):
    size=ndtr(ndtri(.05)+err)
    x=brentq(lambda x:ndtr(x-s)-ndtr(-x-s)-size,0.,16.,xtol=1e-15,rtol=1e-15)
    return ndtr(ndtri(2.*ndtr(x)-1.)+center)
def proof(z,allcells=False):
    assert len(z['J'])==11 and np.array_equal(z['mask'],z['W']>=144.)
    J=z['J'];a=np.sqrt(z['W'])
    tt=abs(z['days'])*DAY_SCALE
    gate=z['W']>0 if allcells else z['mask']
    m=gate&(tt[:,None]<=14.)
    assert (m.sum(axis=0)>0).all()
    # Each window is normalized to the full duration under its own amplitude rule.
    fraction=float(z['W'][m].sum()/z['W'][gate].sum())
    full_rho=float(np.sqrt(z['W'][gate].sum()))
    retained_contrast=float(np.sum(z['contrast'][m]**2)) if not allcells else None
    scale=1./np.sqrt(fraction)
    assert (abs(tt-14.)>.03).all()
    # Direct bound, recomputed from the tap spectrum.
    h=z['p'];tv=np.max(np.sum(abs(z['coeff']),axis=1));R=float(z['R'])
    spec=np.zeros((2,*h.shape),complex)
    for j,t in enumerate(z['delays']):
        spec+=z['coeff'][:,j,None,None]*np.exp(1j*h*t)
    q=np.max(abs(spec),axis=0)*np.sinc(.5*h/np.pi)**6
    w=tv/(1.-R*tv)
    d=q/(1.-q*R)+abs(z['rate'])*(238.*49+49.**2/2)*tv*(1+R*tv)/(1-R*tv)**3
    direct=np.sqrt(z['U_direct'])*np.minimum(w,d)
    assert np.max(abs(direct-z['direct']))<2.e-13
    ray=np.linalg.norm(direct[m])
    orbit=np.linalg.norm(a[m]*((z['loss']+z['trunc']+z['section'])@abs(J.T))[m])
    # Two signs, one chirp prescription (lambda=1), same grid and spin.
    p0=-.5; kap=3./16
    phase=np.exp(-1j*(1.6+2*np.log(.6)))*np.prod([(p0+1j*j*kap)/(p0-1j*j*kap)for j in (1,2)])
    ys=[];C=[];dx=[]
    for row in WITNESSES:
        alpha,beta,r,phi,tau,*tilt=row
        assert abs(alpha)+abs(beta)<=1 and abs(tau)<50 and max(map(abs,tilt))<.19
        t=phase*np.sinc(p0/(2*np.pi))**6*(np.array([alpha,beta])@z['coeff'])@np.exp(1j*p0*z['delays'])
        c=(1.-abs(t)**2)/abs(1.+t)**2
        C.append(c)
        assert c+.00063<.95 or c-.00063>1.05
        # Since lambda=1, add the polynomial coefficients in its last axis.
        pol=np.sum(z['pol'],axis=-1)
        f=np.zeros((501,3))
        for j in range(1,int(z['J0'])+1):
            for i in range(j+1):
                f+=pol[:,:,(j-1)*(j+2)//2+i]*comb(j,i)*alpha**i*beta**(j-i)
        arg=(f+np.array([r,0.,phi]))@J.T+z['F']*tau+z['X']@tilt
        y=a*np.expm1(1j*arg)
        ys.append(y[m]);dx.append(np.linalg.norm(y[gate]))
    h=np.linalg.norm(ys[0]-ys[1])/2.;mid=np.linalg.norm(ys[0]+ys[1])/2.
    D=np.linalg.norm(ys[1])
    # For the calibrated unit ball the two centers can be made identical.
    # A Kerr shift of at most .999 leaves at most .968 for the alternative,
    # in addition to its direct radiation and the orbit error allowance.
    sep=(D+ray+orbit)*scale
    assert sep<.999+.968
    assert .968+scale*(ray+orbit)<1.
    # If no free additive shifts are allowed, use the equal mixture instead.
    upper=cap(scale*h,scale*mid,scale*(ray+orbit))
    assert upper<.377 and scale<1.029 and D<1.878
    if not allcells:
        assert m.sum()==2527 and .94519<fraction<.94520 and .15797<retained_contrast<.15799
    else:
        assert m.sum()==3375 and .94521<fraction<.94522
    if not allcells:
        assert h*scale<1.992 and mid*scale<.0905 and scale*ray+.003<.032
        assert cap(1.992,.0905,.032)<.377
    assert cap(1.993,.091,.031)<.377
    assert mid*scale<.091 and h*scale<1.993 and scale*(ray+orbit)<.031
    return dict(n=int(m.sum()),share=fraction,all_power_gate=allcells,scale=scale,full_rho=full_rho,retained_contrast=retained_contrast,
           span=float(tt.max()),retained_to=float(tt[m.any(1)].max()),C=C,carrier=np.linalg.norm(a[m]),
           direct=ray,orbit=orbit,short_distance=np.linalg.norm(ys,axis=1).tolist(),
           full_distance=dx,upper_no_extra=cap(h,mid,ray+orbit),
           rescaled_gap=sep,rescaled_half=scale*h,rescaled_mid=scale*mid,rescaled_err=scale*(ray+orbit),
           upper_no_extra_rescaled=upper,overlap=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    out={}
    for grid in ('reference','dense'):
        z=read(grid)
        for extra in (False,True):
            out[grid+('_all'if extra else '_selected')]=proof(z,extra)
    print(json.dumps(out,indent=2,allow_nan=False))
