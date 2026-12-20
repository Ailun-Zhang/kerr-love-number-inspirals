"""Independent time quadrature for real carrier overlaps in selected early, crossing and last cells."""
from check import *
from operators import Carrier,gram_cross
from scipy.interpolate import CubicHermiteSpline
from scipy.special import roots_legendre
def sample(job):
    u=load(job);tr=u.track
    T=tr.time/float(tr.q);P=CubicHermiteSpline(T,tr.phases,tr.omega)
    E=np.r_[T[0],(T[1:]+T[:-1])*.5,0.]
    g=Carrier(u);checked=[]
    tags=u.labels['tri23_7'];used=(u.W>=144)&tags[None,:]
    ids=np.flatnonzero(used.any(1));nodes,weights=roots_legendre(42)
    for i in [0,138,234,246,430,431,432,433,439,500]:
        if i not in ids:continue
        r=np.where(ids==i)[0][0];labels=tr.neighbors[r,:int(sum(used[i]))+4]
        J=u.J[labels]
        start,stop=E[i],E[i+1];width=stop-start
        edges=sorted(set([start,start+.16*width,T[i],stop-.16*width,stop]))
        R=np.zeros((2*len(J),2*len(J)));count=0
        for left,right in zip(edges[:-1],edges[1:]):
            dt=right-left
            v=P(np.array([left,(left+right)/2,right]),1)@J.T
            vmax=max(abs(v).max(),abs(2*v[1]-.5*v[0]-.5*v[2]).max())
            n=max(1,int(np.ceil(vmax*dt/3.5)))
            h=dt/n
            for k in range(0,n,512):
                z=np.arange(k,min(k+512,n))[:,None]
                t=left+h*(z+.5*(nodes+1)).ravel()
                x=np.clip(np.minimum(t-start,stop-t)/(.16*width),0.,1.)
                weight=x*x*(3-2*x)*np.tile(weights,len(z))*(h/width)
                phi=P(t)@J.T
                A=np.empty((len(phi),2*len(J)))
                A[:,::2]=np.cos(phi);A[:,1::2]=np.sin(phi)
                R+=(A.T*weight)@A
                count+=len(t)
        S=gram_cross(g,i,labels,labels,.16)
        delta=abs(R-S).max()
        assert delta<1.e-9,(i,delta)
        checked.append((i,count,len(labels),float(delta)))
    print(job,'independent real time check',checked,'max',max(v[-1]for v in checked))
if __name__=='__main__':
    for job in ('reference','dense'):sample(job)
