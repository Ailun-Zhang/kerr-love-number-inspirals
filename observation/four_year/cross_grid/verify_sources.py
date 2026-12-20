"""Optional check against a neighboring Paper III offline verifier, without writing to it.
    python -B verify_sources.py path/to/response
The active directions below use the projection algorithm of response/scores.py.
Only the 20 witness rows are reconstructed. No complete coverage claim is made.
"""
from pathlib import Path
import os,sys
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
if len(sys.argv)!=2:raise SystemExit('Specify the directory containing compact.py, scores.py and data/')
root=Path(sys.argv[1]).resolve()
for name in ['compact.py','scores.py','data']:
    if not (root/name).exists():raise SystemExit('Missing '+str(root/name))
sys.path.insert(0,str(root))
from compact import Bank,unpack,load,math,np
from scores import rebuilt as original
from scipy.interpolate import CubicHermiteSpline,make_interp_spline,PchipInterpolator
from numba import njit
from scipy.stats import ncx2
@njit(cache=False)
def rebuilt(row,J,K,A,B,R,W,L,edges,iterations,filters):
    sign=row[2]
    x,y=complex(sign*.5*(row[3]+row[4]),sign*.5*(row[5]+row[6])),.5*(row[4]-row[3])
    zrad=.5*(row[6]-row[5]);d=math.hypot(y,zrad)
    cx=np.empty(len(J),np.complex128);rx=np.empty(len(J));ry=np.empty(len(J))
    for i in range(len(J)):
        j=J[i];a=K[i]
        ca=x**j;da=j*x**(j-1)
        rem=0.
        # Explicit binomial tail avoids relying on cancellation of the first two terms.
        for u in range(2,j+1):
            r0=1.
            for h in range(u):r0*=float(j-h)/(h+1)
            rem+=r0*d**u*abs(x)**(j-u)
        l=row[7]**a;h=row[8]**a
        cx[i]=ca*.5*(h+l)
        rx[i]=h*(abs(da.real)*y+abs(da.imag)*zrad+rem)+abs(ca.real)*.5*(h-l)
        ry[i]=h*(abs(da.imag)*y+abs(da.real)*zrad+rem)+abs(ca.imag)*.5*(h-l)
    count=int(row[-1])
    n0=edges[1]-edges[0]
    # Inputs here all have equal activity masks across harmonics.
    fac=np.empty(n0,np.complex128);radius=np.empty(n0);direction=np.empty(n0,np.complex128)
    chord=np.empty(n0);height=np.empty(n0)
    total=0.;ort=0.;min_norm=1.e99
    for h in range(count):
        start=edges[h];stop=edges[h+1]
        assert stop-start==n0
        wsum=0.;mean=0j
        for i in range(n0):
            k=start+i
            phi=0.;r=R[k]+1.e-8
            for p in range(len(J)):
                phi+=A[k,p]*cx[p].real+B[k,p]*cx[p].imag
                r+=abs(A[k,p])*rx[p]+abs(B[k,p])*ry[p]
            for p in range(L.shape[1]):
                lo=row[9+2*p];hi=row[10+2*p]
                phi+=.5*L[k,p]*(hi+lo)
                r+=.5*abs(L[k,p])*(hi-lo)
            radius[i]=r
            if r>np.pi:continue
            fac[i]=complex(math.cos(phi),math.sin(phi))
            chord[i]=math.cos(r);height[i]=math.sin(r)
            mean+=W[k]*fac[i];wsum+=W[k]
        if wsum<1.e-11:continue
        mean/=wsum
        for it in range(iterations):
            s=0j;xx=0.;yy=0.;xy=0.
            for i in range(n0):
                if radius[i]>np.pi:continue
                v=mean*fac[i].conjugate()
                z=mean
                if v.real<chord[i]:
                    if abs(v.imag)>height[i]:
                        extra=math.copysign(height[i],v.imag)
                        xx+=W[start+i];yy+=W[start+i]
                    else:
                        extra=v.imag
                        xx+=W[start+i]*fac[i].real**2
                        yy+=W[start+i]*fac[i].imag**2
                        xy+=W[start+i]*fac[i].real*fac[i].imag
                    z=fac[i]*complex(chord[i],extra)
                direction[i]=z
                s+=z*W[start+i]
            if it==iterations-1:
                mean=s/wsum
            else:
                xx+=1.e-7*wsum;yy+=1.e-7*wsum
                f=s-mean*wsum
                mean+=complex(f.real*yy-f.imag*xy,f.imag*xx-f.real*xy)/(xx*yy-xy**2)
                mean/=max(1.,abs(mean))
        sq=0.;drift=0j
        for i in range(n0):
            if radius[i]>np.pi:continue
            direction[i]-=mean
            drift+=direction[i]*W[start+i]
            sq+=W[start+i]*abs(direction[i])**2
        if sq<=1.e-10:continue
        norm=np.sqrt(sq)
        min_norm=min(min_norm,norm)
        ort=max(ort,abs(drift)/norm)
        margin=0.
        for i in range(n0):
            if radius[i]>np.pi:continue
            d0=direction[i]
            z=d0.conjugate()*fac[i]
            away=abs(math.atan2(z.imag,z.real))
            margin+=abs(d0)*W[start+i]*math.cos(min(np.pi,away+radius[i]))
        if margin>0.:
            total+=(margin/norm)**2
            for i in range(n0):
                filters[h,i]=direction[i].conjugate()*math.sqrt(W[start+i])/norm if radius[i]<=np.pi else 0j
    return np.sqrt(total),ort,min_norm

@njit(cache=False)
def panel(rows,J,K,A,B,R,W,L,edges,iterations,pad):
    n0=edges[1]-edges[0]
    pts=np.empty((len(rows),8,n0),np.complex128)
    minsep=1.e99
    for i in range(len(rows)):
        pts[i,:,:]=pad
        v,w,b=rebuilt(rows[i],J,K,A,B,R,W,L,edges,iterations,pts[i])
        minsep=min(minsep,v)
    return pts, minsep

def read(name):
    with np.load(root/'data'/(name+'.npz'),allow_pickle=False) as z:return dict(z)
def check(job,other):
    D=read('modes_'+job)
    E=read('modes_'+other)
    G=read('age_'+job)
    A=read('age_'+other)
    with np.load(here/f'intergrid_{job}.npz',allow_pickle=False) as z: M=dict(z)
    with np.load(here/f'cross_filters_{job}.npz',allow_pickle=False) as z: W=dict(z)
    q=float(D['q'])
    assert np.array_equal(M['J'],D['active']) and np.array_equal(M['J'],E['active'])
    assert np.array_equal(M['T_ref'],D['time']) and np.array_equal(M['T_alt'],E['time'])
    phi=CubicHermiteSpline(E['time'],E['phases'],E['omega']/q)(D['time'])
    diff=np.max(abs((phi-D['phases'])@M['J'].T-M['delta']))
    assert diff<1.e-8
    w=D['per_mission'].sum(axis=0)
    assert np.max(abs(M['w_ref']-w))<1.e-9
    om=D['omega']@D['active'].T
    centered=om-(om*w).sum(axis=0)/w.sum(axis=0)
    assert np.max(abs(M['columns'][:,:,0]-centered))<1.e-10
    u=np.maximum(0.,make_interp_spline(E['time'],E['u'],k=5)(D['time']))
    knots=A['age_knots']
    stokes=make_interp_spline(knots,A['stokes'],k=1)(u)
    factor=PchipInterpolator(knots,A['power'])(u)/make_interp_spline(knots,A['power'],k=1)(u)
    recomputed=(np.einsum('dihc,ihc->dih',G['light'],stokes)*G['exposure'][:,0]*factor[None,:,:]).sum(axis=0)
    eps=np.linalg.norm(np.sqrt(recomputed)-np.sqrt(M['w_alt_at_ref']))
    assert eps<1.e-8
    print(job,'max phase (rad) and norm of amplitude discrepancies',diff,eps,flush=True)
    # Verify the row index order, retained support and actual active directions.
    bank=Bank(job)
    assert np.array_equal(w.ravel()[W['idx']].ravel(),bank.weights)
    rows=unpack('free',job)
    cfg=load('free_'+job)['screen']
    L=np.ascontiguousarray(bank.shapes[:,:1])
    pad=np.zeros_like(W['F'][0])
    lowest=1.e99;maxerr=0.
    for idx,arch in zip(W['rows'],W['F']):
        row=rows[idx]
        A0,B0,R0=bank.panel('free',int(row[0]),int(row[1]))
        args=(bank.j,bank.a,A0,B0,R0,bank.weights,L,bank.edges,abs(cfg['tries']))
        f,margin=panel(row[None,:],*args,pad)
        direct=original(row,*args)
        assert abs(direct[0]-margin)<1.e-7
        lowest=min(lowest,margin-bank.errors-bank.direct-bank.compression-5.e-5)
        maxerr=max(maxerr,np.max(abs(f[0]-arch)))
    assert lowest>12 and maxerr<1.e-7
    print(job,'rows, min support, max direction error',len(W['rows']),lowest,maxerr,flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions must be enabled.')
    check('reference','dense')
    check('dense','reference')
    print('PASS: source maps and selected FREE witnesses agree with the offline tables.')

