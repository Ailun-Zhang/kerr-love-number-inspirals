import math
import numpy as np
from numba import njit
from scipy.special import roots_legendre
class Carrier:
    def __init__(self,u):
        tr=u.track
        t=tr.time/float(tr.q);P=tr.phases;O=tr.omega
        # Some compact tables omit the individual accumulated phases.
        dt=np.diff(t)
        y=np.diff(P,axis=0)
        left=dt[:,None]*O[:-1];right=dt[:,None]*O[1:]
        self.poly=np.column_stack([P[:-1],left,3*y-2*left-right,left+right-2*y,.5*dt])
        self.j=u.J.astype(int)
        self.w=np.max(abs(self.j),axis=0)
        shape=self.shape=(4*self.w+1).astype(int)
        self.origin=2*self.w
        self.nodes,self.weights=roots_legendre(70);self.weights*=.5
        self.count=0
    def cell(self,i):
        A=[]
        for p,ctr in [(i-1,.75),(i,.25)]:
            if 0<=p<len(self.poly):
                a=self.poly[p]
                A.append(np.r_[a[:12],ctr,a[-1]])
        return np.array(A)

@njit(cache=False)
def moment(b,c,d,alpha,nodes,wt):
    if abs(b)<28.:
        ans=0.j
        for k in range(len(nodes)):
            x=nodes[k]
            g=alpha[0]+x*(alpha[1]+x*(alpha[2]+x*alpha[3]))
            ans+=wt[k]*g*np.exp(1j*x*(b+x*(c+x*d)))
        return ans
    v=np.empty(28,np.complex128)
    ss=math.sin(b)/b;cc=-math.cos(b)/b;v[0]=ss
    for k in range(1,28):
        if k%2:v[k]=1j*(cc+k*v[k-1].real/b)
        else:v[k]=ss-k*v[k-1].imag/b
    val=0.j;fac=1.+0.j
    for k in range(9):
        if k:fac*=1j/k
        total=0.j;bc=1.
        for j in range(k+1):
            power=2*k+j
            M=v[power]*alpha[0]+v[power+1]*alpha[1]+v[power+2]*alpha[2]+v[power+3]*alpha[3]
            total+=bc*c**(k-j)*d**j*M
            bc*=(k-j)/(j+1.)
        val+=fac*total
    return val
@njit(cache=False)
def integrate_window(T,L,nodes,wt,refine):
    # Each piece has both orbit and window coefficients in its local [-1,1] coordinate.
    ret=np.zeros(len(L),np.complex128);a=np.zeros(4)
    for k in range(len(L)):
        q=L[k,0];w=L[k,1];e=L[k,2]
        for j in range(len(T)):
            D=T[j]
            b0=D[0]*q+D[1]*w+D[2]*e;b1=D[3]*q+D[4]*w+D[5]*e
            b2=D[6]*q+D[7]*w+D[8]*e;b3=D[9]*q+D[10]*w+D[11]*e
            n=max(1,int(math.ceil(math.sqrt((abs(b2)+4*abs(b3))/.25))))*refine
            h=1./n;v=0.j
            for r in range(n):
                x=-1.+h*(2*r+1)
                ang=b0+x*(b1+x*(b2+x*b3))
                t=h*(b1+x*(2*b2+3*x*b3));s=h*h*(b2+3*x*b3);p=h*h*h*b3
                assert abs(s)+abs(p)<.250000001
                a[0]=D[12]+x*(D[13]+x*(D[14]+x*D[15]))
                a[1]=h*(D[13]+x*(2*D[14]+3*x*D[15]))
                a[2]=h*h*(D[14]+3*x*D[15]);a[3]=h*h*h*D[15]
                v+=np.exp(1j*ang)*moment(t,s,p,a,nodes,wt)
            ret[k]+=D[16]*v/n
    return ret
def partition(C,i,taper):
    T=C.cell(i)
    duration=T[:,13].sum()
    output=[];cursor=0.
    for row in T:
        start=cursor;end=cursor+row[13]/duration;cursor=end
        cuts=[start]+[t for t in [taper,1.-taper]if start<t<end]+[end]
        for a,b in zip(cuts,cuts[1:]):
            mid=.5*(a+b);h=.5*(b-a)
            c=row[12]+.5*((mid-start)/(end-start)-.5)
            d=.5*h/(end-start)
            q,w,r,y=row[:12].reshape(4,3)
            phi=np.r_[q+c*(w+c*(r+c*y)),d*(w+c*(2*r+3*c*y)),d*d*(r+3*c*y),d**3*y]
            if mid<taper or mid>1-taper:
                x=(mid if mid<taper else 1.-mid)/taper
                span=(h if mid<taper else -h)/taper
                poly=[x*x*(3-2*x),6*x*(1.-x)*span,3*(1.-2*x)*span**2,-2*span**3]
            else:poly=[1.,0.,0.,0.]
            output.append(np.r_[phi,poly,b-a])
    a=np.array(output)
    assert abs((a[:,12]+a[:,14]/3)@a[:,16]-(1.-taper))<1.e-10
    return a
def gram_cross(C,i,ids,cols,taper=.12,refine=1):
    a=C.j[ids];b=C.j[cols]
    code=np.ravel_multi_index((a+C.origin).T,C.shape)
    allc=np.ravel_multi_index((b+C.origin).T,C.shape)
    O=np.ravel_multi_index(C.origin,C.shape)
    x=np.vstack((code[:,None]-allc[None,:]+O,code[:,None]+allc[None,:]-O))
    coeff=np.zeros(math.prod(C.shape),complex)
    raw=np.flatnonzero(np.bincount(x.ravel()))
    shifts=np.array(np.unravel_index(raw,C.shape)).T-C.origin
    assert 0<taper<.5
    coeff[raw]=integrate_window(partition(C,i,taper),shifts,C.nodes,C.weights,refine)
    d,s=coeff[x].reshape(2,len(ids),len(cols))
    out=np.empty((2*len(ids),2*len(cols)))
    out[::2,::2]=(d+s).real;out[1::2,1::2]=(d-s).real
    out[::2,1::2]=(s-d).imag;out[1::2,::2]=(s+d).imag
    return out

def opnorm(Z):
    # Operator norms of each 2-column block of the real cross map.
    a=Z[:,::2];b=Z[:,1::2]
    p=np.sum(a*a,axis=0);q=np.sum(b*b,axis=0);r=np.sum(a*b,axis=0)
    return np.sqrt(.5*(p+q+np.hypot(p-q,2*r)))

def map_rows(U,indices,n,a,reg=.005,eps=1.e-9):
    N=len(indices)
    pairidx=np.column_stack((2*indices,2*indices+1)).ravel()
    H=U[:,pairidx]
    assert abs(H-H.T).max()<1.e-7
    H=.5*(H+H.T)
    pen=np.maximum(1.e-10,reg*reg/a[indices]**2)
    pen[:n]=1.e-12
    pri=H+np.diag(np.repeat(pen,2))
    B=np.linalg.solve(pri,np.eye(2*N,2*n)).T
    # Conservative since pointwise w(t)^2 <= w(t).
    Q=B@H@B.T+2*N*eps*(B@B.T)
    T=Q.reshape(n,2,n,2).transpose(0,2,1,3)
    cap=np.linalg.svd(T,compute_uv=False)[:,:,0].sum(axis=1)
    scale=(1.-1.e-7)/np.sqrt(np.maximum(1.,cap))
    F=B*np.repeat(scale,2)[:,None]
    assert np.linalg.eigvalsh(Q*np.repeat(scale,2)[:,None]*np.repeat(scale,2)[None,:]).max()<=1.+1.e-8
    E=F@U
    E[np.arange(2*n),np.arange(2*n)]-=np.repeat(scale,2)
    # Each two-column contaminating block enters with an unknown 2-vector of magnitude a_j.
    # Frobenius norm dominates the operator norm. A tighter 2 by 2 formula follows.
    ea,eb=E[0::2,0::2],E[0::2,1::2];ec,ed=E[1::2,0::2],E[1::2,1::2]
    norms=.5*(np.hypot(ea+ed,ec-eb)+np.hypot(ea-ed,ec+eb))
    err=2*np.sqrt(N)*eps*np.linalg.norm(F.reshape(n,-1),axis=1)
    leak=norms@a+err*a.sum()
    return scale,leak,err*a.sum(),F,norms
