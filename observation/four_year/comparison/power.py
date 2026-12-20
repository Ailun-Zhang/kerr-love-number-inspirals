"""Finite Gaussian experiment; source scale changes only, detector-frame masses fixed."""
import numpy as np
from scipy.stats import ncx2,norm
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq
rho=355.350221240769
def lower(r,g=12,n=92222):
    r=np.asarray(r);a=r/rho
    thr=ncx2.ppf(.05/1025,16,(.95*g*a)**2)
    return np.maximum(0.,1-n*ncx2.sf(thr,16,(1.05*.652*a)**2))
def calibrated(r):
    a=np.asarray(r)/rho
    thr=ncx2.ppf(.05/9225,16,(11.82*a)**2)
    return np.maximum(0.,1-100000*ncx2.sf(thr,16,a**2))
def upper(r,clean=False):
    if clean:s,e,d=1.109,.047,.195
    else:s,e,d=1.034,.042,.194
    a=np.asarray(r)/rho*.95
    # Exact Gaussian mass of the least-favourable central strip for a fixed norm.
    lo=np.zeros_like(a);hi=12.+lo
    for i in range(60):
        mid=(lo+hi)/2
        up=(ndtr(mid-s*a)-ndtr(-mid-s*a))>=ndtr(ndtri(.05)+d*a)
        lo=np.where(up,lo,mid);hi=np.where(up,mid,hi)
    return ndtr(ndtri(2*ndtr(hi)-1)+e*a)
