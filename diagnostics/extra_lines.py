"""Diagnostic at .09 Hz, without fixing total SNR after adding more lines.
All cases use the same nominal amplitude cut. Read together with equal_power.py.
"""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'observation'/'bbo'))
from equal_power import ROOT,load,lift_controls,np,norm,ndtr

def check(root,grid):
    z,t,w,f,ids,days,direct,rad,S,ds,targets,werr=load(root,grid)
    J=t['J'];rp,pairs=lift_controls(z)
    v=z['registered']
    templates=(v[0,:,:,1:3]-v[0,:,:,3:5]+v[-1,:,:,1:3]-v[-1,:,:,3:5])/4
    G=np.concatenate((t['omega'][:,:,None],t['D'][:,:,None],t['A'],templates),axis=2)
    live=(w>=144)&(f>=.09)
    basis=np.zeros(len(J),bool);basis[ids]=True
    low=(J[:,1]==0)&(J[:,2]==4)&np.isin(J[:,0],[0,1,2])
    high=(J[:,1]==0)&(J[:,2]==4)&np.isin(J[:,0],[4,5,6])
    assert low.sum()==high.sum()==3 and (low[basis]|high[basis]).sum()==0
    old=live&basis
    start=days[old.any(axis=1)].max()
    ref=w[old].sum()
    rays=norm(ds)
    assert rays<1
    def run(mask):
        i,h=np.nonzero(mask);a=np.sqrt(w[i,h])
        design=np.einsum('ijk,ij->ik',G[i],J[h])
        eta=np.arcsin(1/a);theta=np.arcsin(5.55/(.95*(a-1)))
        r=np.einsum('ij,ij->i',rad[i],abs(J[h]))
        budget=eta+theta+r
        label=np.empty(len(i),int);nb=0;worst=0.
        for line in np.unique(h):
            k=np.nonzero(h==line)[0]
            phi=rp[:,i[k],:]@J[line]
            q=np.max(abs(np.diff(phi,axis=1)),axis=0)
            const=np.pi+np.max(abs(phi),axis=0)+abs(design[k,:7])@np.array([50.,.5,10.,10.,10.,10.,10.])
            assert max(const+budget[k])<1.e4
            steps=q+np.abs(np.diff(design[k,:7],axis=0))@np.array([50.,.5,10,10,10,10,10])+budget[k[1:]]+budget[k[:-1]]
            gaps=steps>=3.12
            label[k]=nb+np.r_[0,np.cumsum(gaps)];nb+=1+int(gaps.sum())
            worst=max(worst,max(steps[~gaps],default=0.))
        power=np.bincount(label,weights=a*a)
        def center(x):
            return a*(x-np.bincount(label,weights=x*a*a)[label]/power[label])
        m=np.column_stack([center(col) for col in design.T])
        m[:,-2]-=m[:,-1]
        U,s,_=np.linalg.svd(m[:,:-1]/norm(m[:,:-1],axis=0),full_matrices=False)
        assert min(s)>1.e-9
        u=m[:,-1];u=u-U@(U.T@u);d=norm(u);u/=d
        c=a*u
        orth=abs(c@design[:,:7])@np.array([50.,.5,10.,10.,10.,10.,10.])
        orth+=1.e4*sum(abs(np.bincount(label,weights=c)))
        assert orth<1.e-4 and np.max(abs(c@design[:,-2:]-d))<1e-8
        v=np.zeros((501,3));np.add.at(v,i,c[:,None]*J[h])
        sc=max(abs(np.einsum('ij,hij->h',v,rp)-d*pairs.sum(axis=1)))+abs(c)@r
        sigma=norm(c*theta)/5.55;B=sc+norm(c*eta)+1.e-4
        bad=2*len(i)*ndtr(-5.55);coverage=1-bad-2*ndtr(-1.97)
        success=max(0.,1.-bad-2*ndtr(-(.89*d-2*B-1.97*sigma)/sigma))
        lines=len(np.unique(h))
        return dict(labels=lines,rows=len(i),splits=nb-lines,earliest_day=max(days[i]),
                    extra_power=w[mask&~old].sum()/ref,rho=norm(a),d=d,max_step=worst,
                    sigma=sigma,B=B,orth=orth,bad=bad,coverage=coverage,success=success)
    modes={str(int(j[0])):float(max(days[live[:,k]])) for k,j in enumerate(J) if low[k] or high[k]}
    out=dict(starts_for_m4=modes,direct_in_global_budget=rays,
             baseline=run(old),add_low=run(old|(live&low)),add_high=run(old|(live&high)),
             add_high_late=run(old|(live&high&(days[:,None]<=start))),full=run(live))
    assert out['full']['coverage']>.95 and out['full']['success']>.38
    return out

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable Python assertions.')
    result={k:check(ROOT,k) for k in ('reference','dense')}
    print(json.dumps(result,indent=2,allow_nan=False,default=float))
