"""Circular aligned torque illustration, completely separate from the EMRI receiver."""
from pathlib import Path
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
import math, csv
from fractions import Fraction as F
from statistics import NormalDist
import numpy as np
D=Path(__file__).resolve().parent
def ceiling():
    # Polynomial U^2 - A^2 - r^2 B^2 on [0,1], degree 34, exact rationals.
    U=F("0.238571299");r=F("0.075471")
    coef=[F(0)]*35
    coef[0]=U*U
    for poly in ({0:F('.2370649447'),3:-F('1.0035179661'),12:F(1)},
                 {0:-r*F('.3546669551'),17:r}):
        for i,a in poly.items():
            for j,b in poly.items():coef[i+j]-=a*b
    # x^k = sum_{i=k}^n binom(i,k)/binom(n,k) B_{i,n}(x).
    beta=[sum(coef[k]*math.comb(i,k)/math.comb(34,k) for k in range(i+1)) for i in range(35)]
    def positive(b,depth=0):
        if min(b)>0:return 1,min(b)
        if depth>=45:raise ArithmeticError("Failed to enclose the polynomial")
        # Midpoint de Casteljau subdivision, preserving both endpoints.
        left=[b[0]];right=[b[-1]]
        while len(b)>1:
            b=[(u+v)/2 for u,v in zip(b,b[1:])]
            left.append(b[0]);right.append(b[-1])
        n1,l1=positive(left,depth+1);n2,l2=positive(right[::-1],depth+1)
        return n1+n2,min(l1,l2)
    cells,minimum=positive(beta)
    x=(5-math.sqrt(10))/15;y=(15-math.sqrt(65))/40
    g=lambda x:1-5*x+5*x*x
    P=x*g(x); Q=y*y*g(y)
    rate=(288/5)*.15**2.5*Q/P
    # The two interior stationary points follow from differentiating eta*g, eta^2*g.
    assert P>g(.25)*.25 and Q>g(.25)/16 and rate<float(r)
    bound=2*NormalDist().inv_cdf(.95)/((5*650/4096)*.15**6*P*float(U))
    assert bound>2.69e7
    print('Positive rational Bernstein certificates',cells,'minimum coefficient',float(minimum))
    print('r_*',rate,'required carrier SNR at least',bound)
def example():
    pi=np.pi;T=6000*4.925490947641267e-6;eta=5/36;K=.363786
    year=365.25*86400;dl=3.0856775814913673e25/299792458
    x0=(.15**-4+256*eta*4*year/(5*T))**(-.25)
    f0=x0**1.5/(pi*T);fe=.15**1.5/(pi*T)
    def gl(edges,n):
        t,u=np.polynomial.legendre.leggauss(n)
        h=.5*np.diff(edges)[:,None]
        return np.exp((edges[:-1,None]+h*(1+t)).ravel()),(h*u).ravel()
    def samples(f,w,s,duty):
        W=5/(6*pi**(4/3))*eta*T**(5/3)/dl**2*.8*duty*f**(-4/3)*w/s
        return (pi*T*f)**(2/3),np.sqrt(W)
    S=[]
    with np.load(D/'noise.npz',allow_pickle=False)as table:
        for name in ("LISA","Taiji","TianQin"):
            grid,lp=table[name].T
            lo=max(np.log(max(.0001,f0)),grid[0]);hi=min(grid[-1],np.log(fe))
            edges=np.r_[lo,grid[(lo<grid)&(grid<hi)],hi]
            f,w=gl(edges,3)
            S.append(samples(f,w,np.exp(np.interp(np.log(f),grid,lp)),.5 if name=='TianQin' else 1))
    xS,wS=map(np.concatenate,zip(*S))
    f,w=gl(np.linspace(np.log(.2),np.log(fe),12),6)
    xB,wB=samples(f,w,(5/8)*(2e-49*f*f+4.58e-49+1.26e-51*f**-4),1.)
    def distance(x,w,split=None):
        z=-.5*K*x**8.5-1j*5*K/(576*eta)*x**6
        basic=[np.ones_like(x),1j*np.ones_like(x),1j*x**1.5]
        if split is not None:basic=[a*m for m in (split,~split) for a in basic]
        cols=basic+[1j*x**p for p in (-2.5,-1.5,-1)]
        xy=lambda c:np.r_[c.real,c.imag]
        A=xy(w[:,None]*np.column_stack(cols));A=A/np.linalg.norm(A,axis=0)
        b=xy(w*z)
        v,_,rank,_=np.linalg.lstsq(A,b,rcond=None)
        assert rank==len(cols)
        return np.linalg.norm(b-A@v)
    x=np.r_[xS,xB]; w=np.r_[wS,wB]
    dS=distance(xS,wS);dB=distance(xB,wB)
    both=distance(x,w); split=distance(x,w,np.arange(len(x))<len(xS))
    hyp=np.hypot(dS,dB);share=wS@wS/(w@w)
    ans=dict(rho_A=np.linalg.norm(wS),rho_B=np.linalg.norm(wB),fmin_A=f0,fmax_B=fe,
             d_A=dS,d_B=dB,d_common=both,d_clock_gain_split=split,common_gain=both/hyp,split_gain=split/hyp)
    with (D/'reference.csv').open(encoding='utf-8-sig',newline='') as file:ref=next(csv.DictReader(file))
    print('Millihertz power fraction',share)
    assert abs(share-4.60e-6)<.005e-6
    for k,v in ans.items():
        print(k,v)
        # The manuscript fixes K to six decimals. The archived row used the unrounded coefficient.
        assert math.isclose(v,float(ref[k]),rel_tol=3e-6),(k,v,ref[k])
if __name__=='__main__':
    if not __debug__:raise SystemExit('Leave assertions enabled.')
    ceiling();example();print('PASS')

