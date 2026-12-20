import numpy as np
def family(J):
    n,k,m=J.T
    result={}
    line=(n>=0)&(k==0)&(m>=2)
    result['ladder10']=line&(m<=6)&(n<=1)
    result['symmetric20']=(k==0)&(m>=2)&(m<=6)&(n>=-1)&(n<=2)
    for r in (4,5,6,7,8):
        result['m2_0to'+str(r)]=line&(m==2)&(n<=r)
        result['m23_0to'+str(r)]=line&(m<=3)&(n<=r)
        result['m24_0to'+str(r)]=line&np.isin(m,[2,4])&(n<=r)
    for level in [5,6,7,8]:
        result['tri_'+str(level)]=line&(m+n<=level)
        result['tri24_'+str(level)]=line&(m<=4)&(m+n<=level)
        result['tri23_'+str(level)]=line&(m<=3)&(m+n<=level)
        result['m2polar_'+str(level)]=(n>=0)&((m+k)==2)&(n+m+k<=level)&(k>=0)&(k<=1)
        result['polar23_'+str(level)]=(n>=0)&np.isin(m+k,[2,3])&(n+m+k<=level)&(k>=0)&(k<=1)
        result['tri_plus_'+str(level)]=(n>=0)&(n+k+m<=level)&(((k==0)&np.isin(m,[2,3,4]))|((m==1)&(k==1)))
    result['all']=np.ones(len(J),bool)
    return result

class Score:
    def run(self,choice,h=5.5,b=1.,amin=12.,beta=10.,gain=.95,efficiency=None,extra_mask=None,details=False):
        active=self.labels[choice] if isinstance(choice,str) else choice
        m=(self.W>=amin**2)&active[None,:]
        if extra_mask is not None:m&=extra_mask
        ix,j=np.where(m);a=np.sqrt(self.W[ix,j])
        if efficiency is not None:
            ef=efficiency if efficiency.ndim==2 else efficiency[:,None]
            ef=np.broadcast_to(ef,self.W.shape)
            a=a*np.sqrt(np.maximum(0.,ef[ix,j]))
            m[ix,j]=a>=amin
            ix,j=np.nonzero(m);a=np.sqrt(self.W[ix,j]*ef[ix,j])
        if not len(a):return None
        used=np.unique(j);J=self.J[j]
        O=self.F[ix,j]
        T=np.einsum('ij,ij->i',self.D[ix],J)
        X=np.einsum('ijk,ij->ik',self.A[ix],J)
        V=np.einsum('sij,ij->is',self.V[:,ix],J)
        design=np.column_stack((O,T,X))
        rad=np.arcsin(b/a)+np.arcsin(h/(gain*(a-b)))
        bounds=np.array([50.,.5]+[beta]*5)
        U=np.column_stack((design,V))
        blocks=[];nskip=0;peak=0
        for jj in used:
            sel=np.flatnonzero(j==jj)
            width=abs(np.diff(design[sel],axis=0))@bounds
            width+=np.max(abs(np.diff(V[sel],axis=0)),axis=1)
            width+=rad[sel[1:]]+rad[sel[:-1]]
            peak=max(peak,max(width[width<np.pi],default=0))
            nskip+=int((width>=np.pi).sum())
            for q in np.split(sel,np.flatnonzero(width>=np.pi)+1):
                blocks.append(q)
                U[q]-=np.average(U[q],axis=0,weights=a[q]**2)
        B=(U*a[:,None]);F=B[:,:-2];Y=B[:,-2:]
        s=np.linalg.norm(F,axis=0);good=s>1.e-13
        if not good.any():return None
        H=F[:,good]/s[good]
        coef=np.linalg.lstsq(H,Y,rcond=1.e-11)[0]
        E=Y-H@coef
        u,v=E.T
        step=u-v;den=step@step
        alpha=(-v@step)/den if den else 0.
        scaled=v+alpha*step
        gap=np.linalg.norm(scaled)
        f=np.clip(alpha,0.,1.); pos=np.linalg.norm(v+f*step)
        if gap>0:
            direction=scaled/gap
            margins=direction@E
        else:direction=np.zeros(len(a));margins=np.zeros(2)
        row=dict(job=self.job,cut=self.cut,rule=choice if isinstance(choice,str)else 'custom',amin=amin,nlabels=int(active.sum()),used=len(used),
             blocks=len(blocks),split=nskip,nrows=len(a),maxrow=np.bincount(ix).max(),
             rho=np.linalg.norm(a),rank=np.linalg.matrix_rank(H),max_lift=peak,d200=np.linalg.norm(u),d238=np.linalg.norm(v),
             combined=gap,alpha=alpha,segment=pos,same_sign=bool(0<=alpha<=1),
             disagreement=abs(margins[0]-margins[1]),nuisance_norm=np.linalg.norm(direction@H))
        if details:return row,dict(m=m,J=used,ix=ix,j=j,amp=a,direction=direction,E=E,B=B)
        return row
