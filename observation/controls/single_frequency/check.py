"""Thresholds and saturating measures for a single missing Fourier component."""
from math import pi,cos,sin,isclose
from cmath import exp
a=.5
def calc(b,w):
    return (cos(b*w)-cos(a*w))/(1+cos(b*w))
def root(b,target):
    lo=0.;hi=min(pi/a,pi/(2*b))
    assert calc(b,lo)<target<calc(b,hi)
    for _ in range(65):
        mid=(lo+hi)*.5
        if calc(b,mid)<target:lo=mid
        else:hi=mid
    w=(lo+hi)*.5
    c=cos(b*w);V=.1
    times=(-w,0.,w)
    coeff=[x*V/(1+c) for x in (-.5,c,-.5)]
    F=lambda x:sum(u*exp(1j*x*t)for t,u in zip(times,coeff))
    assert isclose(sum(map(abs,coeff)),V,rel_tol=1e-14)
    assert abs(F(b))<1e-14 and abs(F(a)-V*target)<1e-14
    P=((1+cos(a*w))/(1+c)+sin(a*w)/sin(b*w))/2
    Q=((1+cos(a*w))/(1+c)-sin(a*w)/sin(b*w))/2
    # Sample the consistency of the analytic dual. No continuum proof by sampling.
    val=max(abs(exp(1j*a*t)-P*exp(1j*b*t)-Q*exp(-1j*b*t)) for t in (w*i/1024 for i in range(1025)))
    assert abs(val-target)<1e-13
    return w
if __name__=='__main__':
    if not __debug__:raise SystemExit('Leave assertions enabled.')
    print('bM       safe w/M      two-sign w/M    two-tap null w/M')
    for b in (1/3,9/25,11/30,3/8):
        u=root(b,10/41);v=root(b,10/39);t=pi/(2*b)
        assert 0<u<v<t
        print(f'{b:.5f} {u:13.9f}  {v:13.9f}  {t:13.9f}')
        if b==11/30:assert 2.885<u<2.895 and 2.955<v<2.965 and 4.275<t<4.285
    print('PASS')

