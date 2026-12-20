"""Reconstruct periodic filter supports from the compressed phase bank.
Use --full to read all 953,691 score boxes. Default mode checks a deterministic subsample.
"""
from compact import *
from numba import njit
import argparse, time
@njit(cache=False)
def rebuilt(row,J,K,A,B,R,W,L,edges,iterations):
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
        if margin>0.:total+=(margin/norm)**2
    return np.sqrt(total),ort,min_norm
@njit(cache=False)
def verify_panel(rows,J,K,A,B,R,W,L,edges,iterations):
    out=np.empty((len(rows),3))
    for i in range(len(rows)):
        out[i]=rebuilt(rows[i],J,K,A,B,R,W,L,edges,iterations)
    return out

def verify(bank,case,step=1):
    t0=time.time()
    job=bank.job
    header=load(case+"_"+job)
    record=header["screen"]
    raw=unpack(case,job)
    labels=record['panels']
    count=record['N']
    edges=np.cumsum([0]+[r[4] if case=='free' else r[2] for r in labels])
    assert count==edges[-1]==len(raw)
    assert np.all((raw[:,-1]>=1.)&(raw[:,-1]<=8.))
    shapes=np.ascontiguousarray(bank.shapes[:,:1 if case=="free" else 2])
    costs=bank.errors+bank.direct+bank.compression
    target=12. if case=="free" else 18.
    assert abs(record['g']-target)<1.e-11
    lowest=1.e99;maxerr=0.;tested=0;bad=[]
    for i,p in enumerate(labels):
        rows=raw[edges[i]:edges[i+1]]
        assert np.all(rows[:,0]==p[0]) and np.all(rows[:,1]==p[1])
        if not len(rows):continue
        if step!=1:rows=rows[::step]
        A,B,R=bank.panel(case,p[0],p[1])
        scores=verify_panel(rows,bank.j,bank.a,A,B,R,bank.weights,shapes,bank.edges,abs(record['tries']))
        assert np.isfinite(scores).all()
        tested+=len(rows)
        maximum=np.max(scores[:,1])
        maxerr=max(maxerr,maximum)
        margin=np.min(scores[:,0])-costs-5.e-5
        if margin<target or maximum>1.e-5:bad.append((int(i),float(margin),float(maximum)))
        lowest=min(lowest,margin)
        if (i+1)%100==0:print(job,case,'panels',i+1,'tested',tested,'seconds',round(time.time()-t0,1),flush=True)
    result=dict(job=job,case=case,full=step==1,N=count,tested=tested,
        margin=float(lowest),target=target,orthogonality=float(maxerr),bad=bad[:10],
        seconds=round(time.time()-t0,3))
    print(json.dumps(result),flush=True)
    if step==1:assert tested==count
    assert not bad
    return result
def main():
    if not __debug__:raise RuntimeError("Run with assertions enabled.")
    arg=argparse.ArgumentParser()
    arg.add_argument('--full',action='store_true')
    arg.add_argument('--job',choices=['reference','dense','both'],default='both')
    arg.add_argument('--case',choices=['free','mass','both'],default='both')
    cfg=arg.parse_args()
    jobs=('reference','dense')if cfg.job=='both' else (cfg.job,)
    cases=('free','mass')if cfg.case=='both' else (cfg.case,)
    records=[]
    for job in jobs:
        bank=Bank(job)
        for case in cases:
            records.append(verify(bank,case,1 if cfg.full else 127))
        del bank
    print("PASS",sum(x['tested'] for x in records),"supports checked", "full" if cfg.full else "subsample only")
if __name__=='__main__':main()
