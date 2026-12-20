"""Self-contained label geometry and partition. Full replay reuses the immutable
short_return data and its contrast.py, placed next to this directory.
"""
import os,sys,json,itertools,math,cmath,argparse,time
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
from types import SimpleNamespace
from pathlib import Path
from math import comb,factorial
import numpy as np
ROOT=Path(__file__).resolve().parent
def phase(c):
    p=-.5;G=np.exp(-1j*(1.6+2*np.log(.6)+c*.5))
    for v in [3/16,3/8]:G*=(p+1j*v)/(p-1j*v)
    return G
def moments(e):
    c=np.cos(e.half*.5)
    return 2/(1+c),(1-c)/(1+c)
def set_parts(e,p):assert p==1 and e.parts==1
def geometry(core,info,config):
    W=core.W; w=np.sqrt(W);S=info['shapes'];Z=info['columns']
    assert np.linalg.norm(core.S[:,0]-Z[:,0])<1.e-8
    assert np.linalg.norm(core.D-Z[:,1])<1.e-8
    assert np.max(np.abs(S[:,0]-Z[:,0]))<1.e-9
    m=config['model']['orbital']
    assert m['columns']==['lnM','lnq','spin','ecc','inc'] and m['widths']==[.25]*5
    maps=np.vstack([m['shift'],m['rotation']])
    shapes=S*w[:,None]
    mag=np.linalg.norm(shapes[:,0])
    A=Z[:,1:]*(w[:,None]*np.r_[.5,np.repeat(.25e-6,5)][None,:])
    E=A-shapes@maps
    T=np.diag([mag**2,1.,1.])
    assert mag<13.35 and abs(shapes.T@shapes-T).max()<1.e-8
    limits=abs(maps).sum(1);limits[0]+=50
    assert abs(limits-config['limits']).max()<1.e-10 and np.all(limits<[53.564,59.314,7.126])
    corners=np.array(list(itertools.product([-1.,1.],repeat=6))).T
    residual=np.linalg.norm(E@corners,axis=0)
    assert max(residual)<.852 and abs(max(residual)-m['omitted'])<1.e-8
    assert abs(shapes.T@E).max()<1.e-8
    return np.linalg.norm(A@corners,axis=0).max(),max(residual)
def operators(base):
    L=np.zeros((18,48))
    for r in range(3):L[r:r+16,r*16:r*16+16]=base.bern
    H=np.array([[comb(k,f)/comb(15,f) if k>=f else 0. for f in range(16)]for k in range(16)])
    wt=np.ones(48);wt[[0,-1]]=np.sqrt(10.6)
    out={}
    for j,a in zip(base.j,base.aord):
        tmp=H@np.array([(1j*j/8)**f/factorial(f)for f in range(16)])
        z=(np.exp(1j*j*.125*(np.arange(3)-1.5))[:,None]*tmp).ravel()
        D=np.stack([z.real,z.imag])
        if (j,a)==(1,0):D=np.vstack([D,np.ones(len(z))])
        fit=(L*wt)@np.linalg.pinv(D*wt)
        out[j,a]=np.column_stack([fit,L-fit@D])
    return out
def panel(base,ops,S,p):
    A=[];B=[];err=np.zeros(len(base.W));mass=None
    c=150.125+.25*p
    for Y,j,a in zip(base.Y,base.j,base.aord):
        V=Y[:,p+24:p+42]@ops[j,a]
        x=V[:,0];y=V[:,1]
        if (j,a)==(1,0):
            mass=V[:,2]
            gap=abs(V[:,3:]).max(1)+((j/8)**16/factorial(16)+3.e-12)*(abs(x)+abs(y))+1.e-8
            x=x+2/(1+np.cos(.1875))*mass
        else:gap=abs(V[:,2:]).max(1)+((j/8)**16/factorial(16)+2.e-12)*(abs(x)+abs(y))+2.e-9
        u=(c/251)**(2*a)
        err+=u*gap+(((c+.375)/251)**(2*a)-u)*(abs(x+1j*y)+gap)
        if (j,a)==(2,0):
            x=x+base.T['real2'][p];y=y+base.T['imag2'][p]
        A.append(x);B.append(y)
    L=np.column_stack([S,base.T['neutral'][p],mass])
    R=np.vstack([err+np.maximum(base.T[f't{i}'][p],0) for i in range(3)])
    return np.column_stack(A),np.column_stack(B),L,R
def discard(b,s,c,e):
    # Allow the static complex disk around the nominal spin response.
    x0,x1,y0,y1=b[:4];ymin=max(0.,y0,-y1)
    h=.0625/e.parts
    if ymin*np.cos(h)>np.sin(e.w/2)+x1*np.sin(h)+1.e-13:return True
    z=s*phase(c);rr=[.1*(z*complex(x,-y)).real for x in (x0,x1) for y in (y0,y1)]
    lo=np.hypot(x0,ymin);hi=np.hypot(x1,max(abs(y0),abs(y1)))
    if lo>1.+1.e-13:return True
    radius=e.spin_guard
    a=max(0.,.1*lo-radius);q=min(.1,.1*hi+radius)
    if q<1/41-1.e-13:return True
    return min(.05-1.9*(max(rr)+radius)-1.95*q*q,.05+2.1*(min(rr)-radius)+2.05*a*a)>1.e-13
def cover_panel(e,cfg,record,rows):
    p,tag,num,_,_=record;set_parts(e,p)
    c=e.center(tag);extra=[x for lim in e.limits for x in [-2*lim,2*lim]]
    h=e.half/2;y=np.sin(h)+1.e-12;b=np.cos(h);alpha,m=moments(e);m+=1.e-11
    fac=[1.,1.,.015,.008]+[cfg['eta']]*(len(e.limits)-1)+[.8]
    seen=0;ex=0;cuts=0;index=9+2*len(e.limits)
    assert rows.shape[1]==index+10
    for s in [-1.,1.]:
        queue=[([0.,1.,-y,y,0.,(c/251)**2,*extra,-m,m],0)]
        while queue:
            box,depth=queue.pop();assert depth<=46
            x0,x1,y0,y1=box[:4];ymin=max(0.,y0,-y1)
            delta=np.sin(h)/b**2*(y-ymin)+1.e-10
            ml=max(box[-2],x0*(1./b-alpha)-delta);mh=min(box[-1],x1*(1./b-alpha)+delta)
            if seen<num:
                r=rows[seen]
                desired=list(r[3:index])+list(r[index+4:index+6])
                if r[0]==p and r[1]==tag and r[2]==s and r[-3]==depth and max(abs(x-y)for x,y in zip(box,desired))<1.e-12:
                    lower=max(10/41-10*e.spin_guard,np.hypot(x0,ymin))
                    upper=min(1.,np.hypot(x1,max(abs(y0),abs(y1))))
                    assert r[index]<=lower**2+1.e-13 and r[index+1]>=upper**2-1.e-13
                    assert r[index+2]<=min(s*ml,s*mh)+1.e-13 and r[index+3]>=max(s*ml,s*mh)-1.e-13
                    assert upper<=[.3,.5,1.][int(r[-4])]+1.e-13
                    seen+=1;continue
            if ml>mh+1.e-13 or discard(box,s,c,e):ex+=1;continue
            sizes=[d*(box[2*i+1]-box[2*i])for i,d in enumerate(fac)]
            k=2*sizes.index(max(sizes));mid=(box[k]+box[k+1])/2
            left=box.copy();right=box.copy();left[k+1]=mid;right[k]=mid
            queue.extend([(right,depth+1),(left,depth+1)]);cuts+=1
    assert seen==num and seen+ex==cuts+2
    return ex

def run(job,full):
    from replay import Joint,lagrange
    core=Joint(job)
    cfg=json.loads((ROOT/f'{job}.json').read_bytes());z=dict(np.load(ROOT/f'{job}.npz'))
    rows=np.column_stack([z[f'v{k}'][z[f'i{k}']]for k in range(24)]+[np.zeros(cfg['N'])])
    assert rows.shape==(cfg['N'],25) and len(cfg['panels'])==400
    maxnorm,rem=geometry(core,z,cfg)
    e=SimpleNamespace(half=.375,w=.25,limits=cfg['limits'],spin_guard=3.e-5,parts=1,center=lambda i:142.125+.25*i)
    seen=0;excluded=0;minraw=1.e99;leak=0.;nerr=0.;stamp=time.perf_counter()
    if full:
        from contrast import summary
        core.restore();core.bern=lagrange();ops=operators(core)
    for k,info in enumerate(cfg['panels']):
        assert info[0]==1 and info[1]==k+32
        sub=rows[seen:seen+info[2]]
        excluded+=cover_panel(e,cfg,info,sub)
        seen+=len(sub)
        if full and len(sub):
            A,B,L,R=panel(core,ops,z['shapes'],k)
            for g in range(3):
                use=sub[sub[:,-4]==g]
                if not len(use):continue
                v=summary(use,core.j,core.aord,A,B,R[g],core.W,L,core.edge)
                assert np.isfinite(v).all()
                minraw=min(minraw,min(v[:,0]));leak=max(leak,max(v[:,1]));nerr=max(nerr,max(v[:,2]))
        if (k+1)%100==0:print(job,k+1,seen,round(time.perf_counter()-stamp,2),flush=True)
    assert seen==len(rows) and seen<=350000
    if full:assert minraw>=15.348 and leak<1.e-5 and nerr<1.e-9
    print(json.dumps(dict(job=job,checked=seen,excluded=excluded,full=full,minraw=minraw if full else None,
           leakage=leak if full else None,unit_error=nerr if full else None,corner=maxnorm,
           residual=rem,seconds=time.perf_counter()-stamp)),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled.')
    a=argparse.ArgumentParser();a.add_argument('--base',type=Path,default=ROOT.parent/'short_return')
    a.add_argument('--full',action='store_true');a.add_argument('--job',default='both')
    args=a.parse_args()
    assert (args.base/'replay.py').is_file() and (args.base/'data'/'line_reference.npz').is_file()
    sys.path.insert(0,str(args.base.resolve()))
    for j in (['reference','dense'] if args.job=='both' else [args.job]):run(j,args.full)
