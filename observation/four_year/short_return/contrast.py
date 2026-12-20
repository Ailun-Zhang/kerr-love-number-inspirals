import math
import numpy as np
from numba import njit
@njit(cache=False)
def contrast(row,J,K,A,B,R,W,L,edges):
    # Rebuild every power radius independently by a positive binomial sum.
    z=row[2]*complex((row[3]+row[4])/2,(row[5]+row[6])/2)
    dx=(row[4]-row[3])/2;dy=(row[6]-row[5])/2;rad=np.hypot(dx,dy)
    xr=np.empty(len(J));yr=np.empty(len(J));cen=np.empty(len(J),np.complex128)
    for k in range(len(J)):
        j=J[k];a=K[k]
        p=z**j;d=j*z**(j-1)
        tail=0.;bc=float(j)
        for t in range(2,j+1):
            bc*=(j+1-t)/t
            tail+=bc*abs(z)**(j-t)*rad**t
        v0=row[7]**a;v1=row[8]**a
        cen[k]=p*(v1+v0)/2
        xr[k]=v1*(abs(d.real)*dx+abs(d.imag)*dy+tail)+.5*(v1-v0)*abs(p.real)
        yr[k]=v1*(abs(d.imag)*dx+abs(d.real)*dy+tail)+.5*(v1-v0)*abs(p.imag)
    n=edges[1]; nh=len(edges)-1
    direction=np.zeros((nh,n),np.complex128)
    freq=np.empty(n,np.complex128);radius=np.empty(n)
    chord=np.empty(n);height=np.empty(n)
    total=0.;bleed=0.;p00=0.;p01=0.;p11=0.;nerr=0.
    for h in range(nh):
        a=edges[h];assert edges[h+1]==a+n
        # If the promised separation has not yet reached 14,
        # use remaining harmonics even after the screening stage stopped.
        enabled=h<row[-2] or total<14.**2
        w0=0.;avg=0j
        if enabled:
            for i in range(n):
                l=a+i
                phi=.5*((row[9]+row[10])*L[l,0]+(row[11]+row[12])*L[l,1])
                r=R[l]+.5*((row[10]-row[9])*abs(L[l,0])+(row[12]-row[11])*abs(L[l,1]))+1.e-8
                for coord in range(2,L.shape[1]):
                    lo=row[9+2*coord];hi=row[10+2*coord]
                    phi+=.5*(lo+hi)*L[l,coord]
                    r+=.5*(hi-lo)*abs(L[l,coord])
                for k in range(len(J)):
                    phi+=A[l,k]*cen[k].real+B[l,k]*cen[k].imag
                    r+=abs(A[l,k])*xr[k]+abs(B[l,k])*yr[k]
                radius[i]=r
                if r>np.pi:continue
                freq[i]=complex(math.cos(phi),math.sin(phi))
                chord[i]=math.cos(r);height[i]=math.sin(r)
                avg+=W[l]*freq[i];w0+=W[l]
        power=0.
        if w0>1.e-11:
            avg/=w0
            for it in range(6):
                d0=0j;xx=1.e-7*w0;xy=0.;yy=xx
                for i in range(n):
                    if radius[i]>np.pi:continue
                    t=avg*freq[i].conjugate()
                    trial=avg;w=W[a+i]
                    if t.real<chord[i]:
                        if abs(t.imag)>height[i]:
                            yy+=w;xx+=w;y=math.copysign(height[i],t.imag)
                        else:
                            xx+=w*freq[i].real**2
                            xy+=w*freq[i].real*freq[i].imag
                            yy+=w*freq[i].imag**2
                            y=t.imag
                        trial=complex(chord[i],y)*freq[i]
                    direction[h,i]=trial;d0+=w*trial
                if it==5:avg=d0/w0
                else:
                    d0-=avg*w0
                    avg+=complex(d0.real*yy-d0.imag*xy,d0.imag*xx-d0.real*xy)/(xx*yy-xy*xy)
                    avg/=max(1.,abs(avg))
            # Center once more to remove numerical residual before normalizing.
            leak=0j
            for i in range(n):
                if radius[i]>np.pi:continue
                direction[h,i]-=avg
                leak+=W[a+i]*direction[h,i]
            for i in range(n):
                if radius[i]>np.pi:continue
                direction[h,i]-=leak/w0
                direction[h,i]*=np.sqrt(W[a+i])
                power+=abs(direction[h,i])**2
        if power<1.e-10:
            # Unit contrast between the two largest epoch amplitudes.
            direction[h,:]=0.
            norm=np.sqrt(W[a]+W[a+1])
            direction[h,0]=np.sqrt(W[a+1])/norm
            direction[h,1]=-np.sqrt(W[a])/norm
        else:
            norm=np.sqrt(power)
            margin=0.
            for i in range(n):
                if radius[i]>np.pi:continue
                direction[h,i]/=norm
                arg=direction[h,i].conjugate()*freq[i]
                margin+=abs(direction[h,i])*np.sqrt(W[a+i])*math.cos(min(np.pi,radius[i]+abs(math.atan2(arg.imag,arg.real))))
            total+=max(0.,margin)**2
        # Norm for each of the two real quadratures, weighted anchor leakage,
        # and both complex derivatives at the Kerr anchor.
        leak=0j;clock=0j;grid=0j;norm2=0.
        for i in range(n):
            t=direction[h,i].conjugate()*np.sqrt(W[a+i])
            leak+=t;clock+=t*L[a+i,0];grid+=t*L[a+i,1]
            norm2+=abs(direction[h,i])**2
        bleed+=abs(leak)**2
        nerr=max(nerr,abs(norm2-1.))
        p00+=abs(clock)**2;p01+=(clock.conjugate()*grid).real;p11+=abs(grid)**2
    out=np.array([np.sqrt(total),np.sqrt(bleed),nerr,p00,p01,p11])
    return out,direction
@njit(cache=False)
def summary(rows,J,K,A,B,R,W,L,edges):
    out=np.empty((len(rows),6))
    for i in range(len(rows)):
        out[i]=contrast(rows[i],J,K,A,B,R,W,L,edges)[0]
    return out

