"""Recompute the deterministic resonance-window diagnostic on an offline data bundle.
Run python -B replay.py ../response reference (or dense). The supplied distances are checked after the fit.
All fitted coefficients add to the alternative orbital phase. They are stress-test
coordinates, not estimates of astrophysical jumps or posteriors. Keep assertions on.
"""
from pathlib import Path
import os,sys,csv,json
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.optimize import lsq_linear,brentq
from functools import lru_cache
here=Path(__file__).resolve().parent
if len(sys.argv)!=3:raise SystemExit('Use python -B replay.py path/to/response reference  (or dense)')
data=Path(sys.argv[1]).resolve()/'data'
def read(key):return json.loads((data/(key+'.json')).read_text(encoding='utf8'))
def data_job(job):
    with np.load(data/f'modes_{job}.npz') as src:M=dict(src)
    w=M['per_mission'].sum(axis=0);J=M['active'].astype(float)
    on=w.sum(axis=1)>0.
    runs=[k for k in np.split(np.arange(len(on)),np.where(np.diff(on))[0]+1) if on[k[0]]]
    assert len(runs)==6 and sum(map(len,runs))==481
    return M,J,w,M['omega']@J.T,runs
def taps(b):return np.array([.040810831370640344,b,-.05593279690658219])
b=.002156745884225028
ratios=[4/5,3/4,2/3,3/5,1/2]
class Orbit:
    def __init__(self,job):
        self.job=job
        M,J,w,om,runs=data_job(job)
        self.M,self.J,self.w,self.runs=M,J,w,runs
        self.om=M['omega']
        self.mass=1.e-6*np.stack((M['phases'],M['omega']*M['time'][:,None]/float(M['q'])),axis=-1)
        with np.load(data/f'age_{job}.npz') as raw:age=dict(raw)
        self.q=float(M['q']);u=M['u'];self.u=u
        self.U=make_interp_spline(np.linspace(0.,age['source_knots'][-1],len(age['nodes'])),age['nodes'],k=5)
        self.frequency=make_interp_spline(u[::-1],M['omega'][::-1],k=5)
        self.crossings=[brentq(lambda x:self.frequency(x)[0]/self.frequency(x)[1]-r,0.,u[0]) for r in ratios]
        self.jumpmap=[];self.y_jumps=[]
        for i,uc in enumerate([u[0]]+self.crossings):
            start=runs[i][0]
            if i:assert u[start]<uc<u[runs[i-1][-1]]
            # State perturbation immediately after crossing at fixed log-p.
            # Enforce continuity of physical phase by choosing dP*=Omega_* dT*.
            block=np.zeros((len(u),3,3))
            block[start:]=self.map_at(u[start:],uc)
            assert abs(self.map_at(np.array([uc]),uc)).max()<1.e-10
            self.jumpmap.append(block)
        self.jumpmap=np.stack(self.jumpmap,axis=-1) # epoch, angle, three jump coords, crossing
    def map_at(self,v,uc):
        om=self.frequency(v);oc=self.frequency(uc)
        X=self.U(v);Z=self.U(uc)
        J=(X[:,3:,:]-Z[None,3:,:]-om[:,:,None]*(X[:,2:3,:]-Z[None,2:3,:]))@np.linalg.inv(Z[:2,:2])
        return np.concatenate([J*1.e-6/self.q,(oc-om)[:,:,None]],axis=-1)
    def obs(self,all_lines=False):
        if all_lines:return self.M['J'].astype(float),self.M['nominal']
        return self.J,self.w
    def columns(self,shape='clock',nseg=6,mass=False):
        C=[]; names=[]
        if shape in ('global','jump','basejump'):
            C.append(self.om);names.append('dt')
        if shape in ('clock','segpost','segall'):
            for i,k in enumerate(self.runs[:nseg]):
                v=np.zeros_like(self.om);v[k]=self.om[k];C.append(v);names.append(f'dt{i}')
        if shape in ('jump','basejump','segpost','segall'):
            for i in range(nseg):
                if i==0 and shape in ('jump','segpost'):continue
                for p in range(3):
                    if p==2 and (i==0 or shape in ('segpost','segall')):continue
                    C.append(self.jumpmap[:,:,p,i]);names.append(f'j{i}_{p}')
        if mass:
            C.extend([self.mass[:,:,0],self.mass[:,:,1]])
            names.extend(['s','h'])
        if not C:return np.empty((len(self.om)*3,0)),[]
        return np.stack(C,axis=-1).reshape(-1,len(C)),names
    @lru_cache(None)
    def root(self,all_lines,segphase,nseg):
        J,W=self.obs(all_lines)
        sets=self.runs[:nseg] if segphase else [np.concatenate(self.runs[:nseg])]
        rows=[]
        for ks in sets:
            wt=W[ks]; total=wt.sum(axis=0)
            A=wt.T[:,:,None]*J[:,None,:]
            A=A.reshape(len(J),-1)/np.sqrt(np.maximum(1.e-100,total))[:,None]
            H=-(A.T@A)
            idx=np.arange(len(ks))[:,None,None]*3
            H[idx+np.arange(3)[None,:,None],idx+np.arange(3)[None,None,:]]+=np.einsum('ih,hj,hk->ijk',wt,J,J)
            e,V=np.linalg.eigh(H)
            assert e.min()>-1.e-7
            # Remove exact phase-offset nulls and roundoff, then validate in data space.
            keep=e>1.e-13*e.max()
            Q=np.zeros((keep.sum(),len(self.om)*3))
            Q[:,(3*ks[:,None]+np.arange(3)).ravel()]=np.sqrt(e[keep])[:,None]*V[:,keep].T
            rows.append(Q)
        return np.vstack(rows)
    def score(self,g,all_lines,segphase,nseg):
        # Minimized over a constant phasor on each selected line and segment.
        J,w=self.obs(all_lines);D=g@J.T
        sets=self.runs[:nseg] if segphase else [np.concatenate(self.runs[:nseg])]
        real_sq=np.zeros_like(w);complex_sq=real_sq.copy()
        for ks in sets:
            wt=w[ks];v=D[ks]
            c=(wt*v).sum(axis=0)/np.maximum(wt.sum(axis=0),1.e-100)
            a=np.angle((wt*np.exp(1j*v)).sum(axis=0))
            real_sq[ks]=wt*(v-c)**2
            complex_sq[ks]=wt*(2*np.sin(.5*(v-a)))**2
        seg=[np.sqrt(complex_sq[k].sum()) for k in self.runs[:nseg]]
        return np.sqrt(complex_sq.sum()),np.sqrt(real_sq.sum()),np.array(seg),complex_sq
class Design:
    def __init__(self,orbit,shape='clock',segphase=True,mass=False,nseg=6,all_lines=False):
        self.o=orbit;self.s=segphase;self.n=nseg;self.a=all_lines
        self.shape=shape;self.mass=mass
        self.Q=orbit.root(all_lines,segphase,nseg)
        self.C,self.names=orbit.columns(shape,nseg,mass)
        A=self.Q@self.C
        self.scale=np.linalg.norm(A,axis=0)
        self.B=A/self.scale[None,:]
        U,s,V=np.linalg.svd(self.B,full_matrices=False)
        assert np.all(s>1.e-10),s
        self.U,self.sv,self.V=U,s,V
    def off(self,F):
        return F-self.U@(self.U.T@F)
    def limits(self,clock=100.,mass=True,jumps=np.inf):
        def c(n):
            if n.startswith('dt') or n.endswith('_2'):return clock
            if n in ('s','h'):return (4.5 if n=='s' else .5) if mass else np.inf
            return jumps
        return np.array([c(s) for s in self.names])
    def fit(self,g,limits=None,check=True):
        z=self.Q@g.ravel()
        x=-(self.V.T@((self.U.T@z)/self.sv))
        if limits is not None and np.max(abs(x)/(self.scale*limits))>1:
            scale=limits*self.scale
            lsq=lsq_linear(self.B,-z,bounds=(-scale,scale),method='bvls',tol=1.e-12,max_iter=500)
            assert lsq.success
            x=lsq.x
        y=x/self.scale
        h=g+(self.C@y).reshape(g.shape)
        ph,lin,seg,d=self.o.score(h,self.a,self.s,self.n)
        err=abs(lin-np.linalg.norm(z+self.B@x))
        if check:assert err<1.e-4,(err,self.names,lin)
        return ph,lin,seg,d,dict(zip(self.names,y)),err
class Pulse:
    def __init__(self,job):
        lag=read('lag_'+job)
        self.lag=lag;self.rows=[]
        self.grid=lag['delay_origin']+lag['delay_step']*np.arange(465)
        with np.load(data/f'lag_{job}.npz') as pack:
            for row in lag['transfer']:
                k=row['key'];a=row['a'];j=row['j']
                self.rows.append((j,a,pack[k+'_left'].T@(pack[k+'_right']*row['quantum'])))
    def get(self,d,w,weights,lam=1.,one=False):
        weights=np.asarray(weights)
        assert 150<=d<=250 and 0.<w<=.5000001 and abs(weights).sum()<=.1000001
        tot=np.zeros(1503)
        for j in range(1,2 if one else 7):
            z=np.polynomial.polynomial.polypow(weights/.1,j)
            t=d+w*(np.arange(len(z))/j-1)
            pt=(t-self.grid[0])/.25
            x0=pt.astype(int)
            ii=x0[:,None]+np.arange(-7,9)
            frac=pt-x0
            # Equally spaced Lagrange basis on -7,...,8
            agrid=np.arange(-7,9)
            A=np.ones((len(z),16))
            for m,v in enumerate(agrid):
                valid=np.arange(16)!=m
                A[:,valid]*=(frac[:,None]-v)/(agrid[None,valid]-v)
            assert abs(A.sum(axis=1)-1).max()<1.e-10
            for l,a,F in self.rows:
                if l!=j:continue
                row=np.bincount(ii.ravel(),weights=(A*(z*(lam*(t/251)**2)**a)[:,None]).ravel(),minlength=465)
                idx=np.flatnonzero(row)
                tot+=F[:,idx]@row[idx]
        return tot.reshape(501,3)
def search(fun,bound,cap=100.,tol=1.e-7):
    # For each cell of length h, F(t) >= min(F_left,F_right)-bound*(h/2)^2.
    # A valid input satisfies F''<=2 bound, in the semiconcave sense.
    z=np.linspace(-cap,cap,9);y=fun(z)
    i=np.argmin(y);u=y[i];arg=z[i]
    left=z[:-1];right=z[1:];lo=y[:-1];hi=y[1:]
    for it in range(55):
        lower=np.minimum(lo,hi)-bound*(.5*(right-left))**2
        if u-lower.min()<=tol:
            return arg,u,max(0.,lower.min()),it
        keep=lower<=u+1.e-9
        L,R,A,B=(v[keep] for v in (left,right,lo,hi))
        assert 0<len(L)<65536
        M=.5*(L+R);C=fun(M);i=C.argmin()
        if C[i]<u:u=C[i];arg=M[i]
        left,right,lo,hi=np.r_[L,M],np.r_[M,R],np.r_[A,C],np.r_[C,B]
    raise RuntimeError('clock subdivision did not converge')
def clockfun(w,v,om,stat='distance'):
    wt=w.sum(axis=0);safe=np.maximum(1.e-90,wt)
    om=om-(om*w).sum(axis=0)/safe
    bound=float((w*om**2).sum())
    # Prune only exact zeros. Keep the common harmonic column index.
    ii,hh=np.where(w>0.)
    p=om[ii,hh];z=(w[ii,hh]*np.exp(1j*v[ii,hh]))
    def F(times):
        values=[]
        for t in times:
            y=z*np.exp(-1j*t*p)
            a=np.bincount(hh,weights=y.real,minlength=len(wt))
            b=np.bincount(hh,weights=y.imag,minlength=len(wt))
            if stat=='distance':
                d2=2*np.sum(wt-np.hypot(a,b))
            else:
                d2=np.sum(wt-(a*a+b*b)/safe)
            values.append(d2)
        return np.array(values)
    return F,bound
def reset(o,g,all_lines,nseg=6,cap=100.,stat='distance',common=False):
    J,W=o.obs(all_lines)
    h=g.copy()
    clocks=[];upper=0.;lower=0.
    sets=[np.concatenate(o.runs[:nseg])] if common else o.runs[:nseg]
    for k in sets:
        fn,coef=clockfun(W[k],g[k]@J.T,o.om[k]@J.T,stat)
        t,x,y,it=search(fn,coef,cap=cap,tol=3.e-8)
        clocks.append(-t)
        h[k]-=t*o.om[k]
        upper+=x;lower+=y
    D,L,seg,d=o.score(h,all_lines,not common,nseg)
    if stat=='distance':assert abs(D*D-upper)<2.e-7
    return np.sqrt(upper),np.sqrt(lower),np.array(clocks),seg,d,h
def fixed_basis(o,g,order,cap=100.,Jidx=None):
    # Project only onto geometry-selected weighted orthogonal polynomials of
    # log semilatus rectum, dropping the constant. No alternative waveform enters.
    ids=np.arange(8) if Jidx is None else np.asarray(Jidx)
    J=o.J[ids];W=o.w[:,ids];seg=[];cl=[];lower=[];byh=[]
    for k in o.runs:
        u=o.u[k]; t=(2*u-u.min()-u.max())/(u.max()-u.min())
        V=np.polynomial.legendre.legvander(t,order)
        f=[];weights=W[k]
        for w in weights.T:
            Q,R=np.linalg.qr(np.sqrt(w)[:,None]*V)
            assert np.min(abs(np.diag(R)))>1.e-10
            assert np.max(abs(Q[:,1:].T@np.sqrt(w)))<1.e-10
            f.append(Q[:,1:].T*np.sqrt(w)[None,:])
        f=np.array(f)
        ang=g[k]@J.T
        om=o.om[k]@J.T
        om-=np.average(om,axis=0,weights=weights)
        bound=((weights*om**2).sum(axis=0)+np.sqrt(weights.sum(axis=0)*(weights*om**4).sum(axis=0))).sum()
        def fh(x):
            v=np.exp(1j*(ang-om*x)).T
            return np.sum(abs((f@v[:,:,None])[:,:,0])**2,axis=1)
        def fun(x):return np.array([fh(l).sum() for l in x])
        tt,y,a,ni=search(fun,bound,cap=cap,tol=3.e-8)
        seg.append(np.sqrt(y));lower.append(np.sqrt(a));cl.append(-tt);byh.append(np.sqrt(fh(tt)))
    return np.linalg.norm(seg),np.linalg.norm(lower),np.array(cl),np.array(seg),np.asarray(byh)
def known(o,g,op,x,diagnostics=False):
    # Optimize independent constant phasors exactly at a chosen nuisance setting.
    J,W=o.obs(op.a);h=g+(op.C@x).reshape(g.shape)
    allv=np.zeros_like(h);f=0.
    groups=o.runs[:op.n] if op.s else [np.concatenate(o.runs[:op.n])]
    phases=[]
    for k in groups:
        w=W[k];v=h[k]@J.T
        phase=-np.angle((w*np.exp(1j*v)).sum(axis=0));v+=phase[None,:]
        phases.append(phase)
        allv[k]=(w*np.sin(v))@J
        f+=(4*w*np.sin(v/2)**2).sum()
    grad=op.C.T@allv.ravel()/op.scale
    if diagnostics:return f,grad,h,np.array(phases)
    return f,grad
def optimize(op,g,clock=100.,jumps=100.,itmax=35):
    # Majorization by the centered unwrapped quadratic at current phases.
    # All coefficients are real and enter through g+C x. True minimum <= attained norm.
    limits=op.limits(clock=clock,jumps=jumps)
    o=op.o
    p0,l0,t0,z0,x0,e=op.fit(g,limits)
    x=np.array([x0[k]for k in op.names])
    a=x*op.scale
    box=limits*op.scale
    K=op.sv[:,None]*op.V
    top,grad=known(o,g,op,x)
    assert abs(top-p0*p0)<1.e-6
    for it in range(itmax):
        q=K@a-(op.V@grad)/op.sv
        fit=lsq_linear(K,q,bounds=(-box,box),method='bvls',tol=1.e-12,max_iter=500)
        assert fit.success
        b=fit.x
        new,newgrad=known(o,g,op,b/op.scale)
        assert new<=top+2.e-6,(top,new)
        if new>top:break
        change=top-new
        top,grad,a=new,newgrad,b
        if change<1.e-11*max(1,top):break
    x=a/op.scale
    f,grad,h,ph=known(o,g,op,x,True)
    p,l,seg,d=o.score(h,op.a,op.s,op.n)
    assert np.max(abs(x)/limits)<1.+1.e-8 and abs(p*p-f)<1.e-6
    return dict(d=p,linear_at_fit=l,dlinear_min=l0,linear_phasor=p0,segment=seg,harm=np.sqrt(d.sum(axis=0)),weights=x,
                labels=op.names,phases=ph,iterations=it+1,cond=op.sv.max()/op.sv.min(),linear_discrepancy=e)
def series(o):
    p=Pulse(o.job)
    return {'short':p.get(200,.5,taps(b)),'long':o.M['smooth'][:,:,0,:].sum(axis=-1),
            'early':p.get(182,.5,[.04385,0,-.05615]),'stress':p.get(249.5,.5,[-.04546,0,.05139])}
def process(job,signals=('short','long','early','stress')):
    o=Orbit(job);registry=series(o)
    print('JOB',job,'modes',len(o.M['J']),'clock +/-100, shape +/-100 in units 1e-6')
    log=[];datafile={}
    def save(name,kind,full,D,lo,seg,**extra):
        key=name+'_'+('all'if full else'eight')+'_'+kind
        row=dict(signal=name,lines='all' if full else'eight',fit=kind,D=float(D),lower=float(lo) if lo is not None else '')
        row.update({f'D{i+1}':float(z)for i,z in enumerate(seg)})
        for j in range(len(seg),6):row[f'D{j+1}']=''
        for field,val in extra.items():datafile[key+'_'+field]=np.asarray(val)
        log.append(row)
        print(key,'%10.6f'%D,np.round(seg,4),flush=True)
    for name in signals:
        g=registry[name];datafile[name+'_g']=g
        for full in (False,True):
            modes=['global','reset','contrast']
            for mode in modes:
                dist,lo,cl,seg,d,h=reset(o,g,full,stat='contrast' if mode=='contrast'else'distance',common=mode=='global')
                J,W=o.obs(full)
                if mode=='contrast':
                    vals=[]
                    for k in o.runs:
                        w=W[k];tot=w.sum(axis=0)
                        z=(w*np.exp(1j*(h[k]@J.T))).sum(axis=0)
                        vals.append(np.maximum(0.,tot-abs(z)**2/np.maximum(tot,1.e-100)))
                    byline=np.sqrt(np.array(vals));seg=np.linalg.norm(byline,axis=1)
                else:byline=np.sqrt(np.stack([d[k].sum(axis=0) for k in o.runs]))
                groups=o.runs if mode!='global' else [np.concatenate(o.runs)]
                ph=[-np.angle((W[k]*np.exp(1j*(h[k]@J.T))).sum(axis=0))for k in groups]
                save(name,mode,full,dist,lo,seg,dt=cl,D_seg_line=byline,phase=ph)
            if not full:
                for order in [1,2,3,6]:
                    ds,ls,cl,seg,byh=fixed_basis(o,g,order)
                    save(name,'poly'+str(order),full,ds,ls,seg,dt=cl,D_seg_line=byh)
            for label,shape,segphase,mass,nseg in [('mass','clock',True,True,6),('jump','jump',False,True,6),('post','segpost',True,True,6),('allshape','segall',True,True,6),('firstmass','clock',True,True,1),('firstshape','segall',True,True,1)]:
                op=Design(o,shape,segphase,mass,nseg,full)
                r=optimize(op,g)
                save(name,label,full,r.pop('d'),None,r.pop('segment'),**r)
    with (here/f'profile_{job}.csv').open('w',encoding='utf-8',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(log[0]));wr.writeheader();wr.writerows(log)
    np.savez_compressed(here/f'profile_{job}.npz',**datafile)

def audit(job):
    # Record small tables: all nuisance coefficients, which constraints saturate,
    # and independently calculated projected norms. Reconstruct geometry-selected
    # response with a weighted polynomial QR and test arbitrary phase slips.
    o=Orbit(job)
    with np.load(here/f'profile_{job}.npz',allow_pickle=False)as f:R=dict(f)
    rows=list(csv.DictReader((here/f'profile_{job}.csv').open()))
    fields=['signal','lines','fit','D','lower','linear_min','condition','dT','s','h']+[
              f'dt{k}'for k in range(6)]+[f'j{i}_{p}'for i in range(6)for p in range(3)]
    abridged=[];maxerr=0.;maxspike=0.;maxnull=0.;maxlin=0.
    for row in rows:
        sig,lines,mode=[row[k]for k in ('signal','lines','fit')]
        label=sig+'_'+lines+'_'+mode
        g=R[sig+'_g'].copy();J,W=o.obs(lines=='all')
        nseg=1 if mode.startswith('first')else 6
        aux={k:row[k] for k in ('signal','lines','fit','D','lower')}
        kvec=R.get(label+'_weights')
        if kvec is not None:
            shape={'jump':'jump','mass':'clock','post':'segpost','allshape':'segall','firstshape':'segall','firstmass':'clock'}[mode]
            C,labels=o.columns(shape,nseg,True)
            assert labels==R[label+'_labels'].tolist()
            g+=(C@kvec).reshape(-1,3)
            aux.update({('dT' if t=='dt'else t):x for t,x in zip(labels,kvec)})
            aux.update(condition=R[label+'_cond'].item(),linear_min=R[label+'_dlinear_min'].item())
            maxlin=max(maxlin,R[label+'_linear_discrepancy'].item())
        else:
            dt=R[label+'_dt']
            if mode=='global':
                g+=o.om*dt[0]
                aux['dT']=dt[0]
            else:
                for i,k in enumerate(o.runs):
                    g[k]+=o.om[k]*dt[i]
                    aux[f'dt{i}']=dt[i]
        score=0.
        phases=R.get(label+'_phases',R.get(label+'_phase'))
        for i,k in enumerate(o.runs[:nseg]):
            wd=np.sqrt(W[k]); theta=g[k]@J.T
            if mode.startswith('poly'):
                # A distinct monomial basis computes the same polynomial subspace.
                order=int(mode[4:]);u=o.u[k]
                coord=(u-u.mean())/max(abs(u-u.mean()))
                poly=np.vander(coord,N=order+1,increasing=True)
                for h in range(8):
                    Q=np.linalg.qr(wd[:,h,None]*poly)[0][:,1:]
                    y=wd[:,h]*np.exp(1j*theta[:,h]); v=Q.T@y
                    score+=np.vdot(v,v).real
                    rot=np.exp(1j*(13.8*(i+1)**2+2.77*(h+1)**3))
                    spike=Q.T@(rot*y)
                    maxspike=max(maxspike,np.max(abs(abs(spike)-abs(v))))
                    maxnull=max(maxnull,np.linalg.norm(Q.T@(rot*wd[:,h])))
            elif mode=='contrast':
                y=wd*np.exp(1j*theta)
                a=(wd*y).sum(axis=0)/np.maximum(W[k].sum(axis=0),1.e-100)
                score+=np.sum(abs(y-wd*a)**2)
            else:
                ph=phases[0 if mode in ('global','jump')else i]
                score+=np.sum(W[k]*abs(np.exp(1j*(theta+ph))-1)**2)
        maxerr=max(maxerr,abs(np.sqrt(score)-float(row['D'])))
        if row['lower']:assert float(row['D'])**2-float(row['lower'])**2<2.1e-7
        abridged.append(aux)
    assert maxerr<1.e-6 and maxnull<1.e-10 and maxspike<1.e-10 and maxlin<1.e-4
    with (here/f'coefficients_{job}.csv').open('w',encoding='utf8',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=fields);wr.writeheader();wr.writerows(abridged)
    print('PASS',job,len(rows),'rows, max score error',maxerr,'phase-slip effect',maxspike,
          'null leakage',maxnull,'weighted linear projection discrepancy',maxlin)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Leave assertions enabled')
    selected=sys.argv[2]
    assert selected in ('reference','dense')
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(prefix='coherence-')as tmp:
        reference_dir=here
        here=Path(tmp)
        process(selected)
        audit(selected)
        name=f'profile_{selected}.csv'
        def read_rows(folder):
            with (folder/name).open(encoding='utf8')as stream:return list(csv.DictReader(stream))
        actual,expected=read_rows(here),read_rows(reference_dir)
        assert len(actual)==len(expected)==88
        for new,old in zip(actual,expected):
            assert all(new[k]==old[k]for k in ('signal','lines','fit'))
            assert np.isclose(float(new['D']),float(old['D']),rtol=1.e-5,atol=2.e-6),old
        print('PASS',selected,'all 88 coherence fits reproduced')

