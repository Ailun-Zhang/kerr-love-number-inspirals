"""Additional phase directions after each masked resonance. Offline diagnostics."""
from pathlib import Path
import sys,os,json
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from scipy.special import ndtr
from numpy.linalg import norm
ROOTDIR=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'observation'/'bbo'
sys.path.insert(0,str(ROOTDIR))
from equal_power import ROOT,load,lift_controls
def scan(grid):
    z,t,w,f,ids,days,direct,rad,S,ds,targets,werr=load(ROOT,grid)
    J=t['J'];rp,pairs=lift_controls(z)
    v=z['registered']
    templates=(v[0,:,:,1:3]-v[0,:,:,3:5]+v[-1,:,:,1:3]-v[-1,:,:,3:5])/4
    G=np.concatenate((t['omega'][:,:,None],t['D'][:,:,None],t['A'],templates),axis=2)
    starts=[0,108,209,334,407,488]
    segs=np.searchsorted(starts,np.arange(501),side='right')-1
    live=w>=144
    n,k,m=J.T
    assert not np.any(live[[106,107,206,207,208,330,331,332,333,403,404,405,406,481,482,483,484,485,486,487]])
    assert norm(ds)<.18
    def check(mask,name,loss='reset',ws=None,leakage=None,mincrit=3.12):
        ww=w if ws is None else ws
        i,h=np.nonzero(mask);a=np.sqrt(ww[i,h])
        design=np.einsum('ijk,ij->ik',G[i],J[h])
        L=np.zeros_like(a) if leakage is None else leakage[i,h]
        eta=np.arcsin((1.+L)/a);eta0=np.arcsin(L/a);theta=np.arcsin(5.55/(.95*(a-1-L)))
        r=np.einsum('ij,ij->i',rad[i],abs(J[h]))
        budget=eta+theta+r
        label=np.empty(len(i),int);nb=0;worst=0.
        seg=segs[i];A=np.eye(6)[seg]
        dt=days[i]
        for line in np.unique(h):
            idx=np.nonzero(h==line)[0]
            phi=rp[:,i[idx],:]@J[line]
            jump=np.max(abs(np.diff(phi,axis=1)),axis=0)
            steps=jump+np.abs(np.diff(design[idx,:7],axis=0))@np.array([50.,.5,10,10,10,10,10])+budget[idx[1:]]+budget[idx[:-1]]
            assert (np.pi+np.max(abs(phi),axis=0)+abs(design[idx,:7])@np.array([50.,.5,10,10,10,10,10])+budget[idx]).max()<1.e4
            gaps=steps>=mincrit
            if loss!='coherent':gaps|=np.diff(seg[idx])!=0
            label[idx]=nb+np.r_[0,np.cumsum(gaps)];nb+=1+int(gaps.sum())
            worst=max(worst,max(steps[~gaps],default=0.))
        power=np.bincount(label,weights=a*a)
        def center(x):
            return a*(x-np.bincount(label,weights=x*a*a)[label]/power[label])
        # Shared constant removed per line and span. Each extra drift is a linear nuisance.
        cols=[design[:,j] for j in range(7)]+[design[:,7]-design[:,8]]
        if loss=='clocks':cols+=[design[:,0]*A[:,j] for j in range(1,6)]
        if loss=='shape':cols.extend(design[:,i0]*A[:,j] for j in range(1,6) for i0 in (0,2,3))
        D=np.column_stack([center(x)for x in cols])
        select=norm(D,axis=0)>1e-8
        U,sv,V=np.linalg.svd(D[:,select]/norm(D[:,select],axis=0),full_matrices=False)
        U=U[:,sv>1.e-10]
        y=center(design[:,8])
        u=y-U@(U.T@y);d=norm(u);u/=d
        c=a*u
        v=np.zeros((501,3));np.add.at(v,i,c[:,None]*J[h])
        # Each independent phase branch contributes to the finite arithmetic guard.
        guard=1.e4*sum(abs(np.bincount(label,weights=c)))+abs(c@design[:,:7])@np.array([50.,.5,10,10,10,10,10])
        guard+=np.max(abs(c@design[:,7:]-d))
        if len(cols)>8:guard+=50*sum(abs(c@np.column_stack(cols[8:])))
        assert guard<1.e-4 and np.isfinite(guard)
        sc=max(abs(np.einsum('ij,hij->h',v,rp)-d*pairs.sum(axis=1)))+abs(c)@r
        sigma=norm(c*theta)/5.55;B=sc+norm(c*(eta-eta0))+abs(c)@eta0+1.e-4
        bad=2*len(i)*ndtr(-5.55)
        def success(rel):
            # For a strain rescaling 1/rel>=1, keep exactly the initial selection
            # and estimator. The angular noise comparator decreases at least as rel.
            # In the normalized score the deterministic allowance is unchanged.
            noise=rel*sigma
            q=(.89*d-B)/noise-1.97
            if q<=0:return 0.
            return max(0.,1.-bad-ndtr(-q+B/noise)-ndtr(-q-B/noise))
        return dict(grid=grid,mode=name,reset=loss,N=len(i),nh=len(np.unique(h)),
                    nblock=int(nb),rho=norm(a),d=d,step=worst,guard=guard,
                    B=B,sigma=sigma,rank=int(U.shape[1]),bad=bad,coverage=1-bad-2*ndtr(-1.97),
                    p=success(1.),p07=success(.7),p05=success(.5))

    eleven=np.isin(np.arange(len(J)),ids)[None,:]&live
    g=w[:,ids][f[:,ids]<.2].sum()/w[:,ids][(f[:,ids]>=.09)&(f[:,ids]<.2)].sum()-1.
    match=w/(1.+g*(f<.2))
    stress=np.load(ROOT/'joint'/('stress_'+grid+'.npz'),allow_pickle=False)
    tap=np.zeros_like(w);leak=tap.copy()
    tap[:,ids]=stress['W32']*stress['active32'];leak[:,ids]=stress['local32']
    assert abs(g-.447399)<1.e-6 and (np.sqrt(2)*norm(ds))<.242
    out=[]
    for name,mask,wt,loc in [('nominal',eleven,None,None),('matched',eleven&(match>=144.),match,None),
                       ('tapered',eleven&(tap>=144.),tap,leak),('full',live,None,None)]:
        for kind in ('coherent','reset','shape'):
            row=check(mask,name,kind,wt,loc)
            row['direct_time']=np.sqrt(2.)*norm(ds)
            out.append(row)
    return out
if __name__=='__main__':
    if not __debug__: raise SystemExit('Keep assertions enabled.')
    print(json.dumps(scan('reference')+scan('dense'),indent=2,default=float))
