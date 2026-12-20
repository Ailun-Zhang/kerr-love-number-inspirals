"""Offline aperture support and calibration replay in the joint half-M experiment."""
import os,sys,time,math,json,argparse
from pathlib import Path
from fractions import Fraction
from math import comb,factorial
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','NUMBA_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
import numpy as np
from cover_joint import walk
ROOT=Path(__file__).resolve().parent;DATA=ROOT/'data'
def lagrange():
    V=[]
    for i in range(-7,9):
        co=[Fraction(1)]
        for j in range(-7,9):
            if j==i:continue
            z0=Fraction(-j,i-j);z1=Fraction(1-j,i-j)
            co=[x*z0+y*z1 for x,y in zip(co+[0],[0]+co)]
        V.append([float(c/comb(15,k)) for k,c in enumerate(co)])
    return np.array(V)
def transforms(powers):
    M=lagrange()
    H=np.array([[comb(k,j)/comb(15,j) if k>=j else 0. for j in range(16)]for k in range(16)])
    L=np.zeros((20,80))
    for i in range(5):L[i:i+16,16*i:16*i+16]=M
    W=np.ones(80);W[0]=W[-1]=np.sqrt(17.)
    out={}
    for j,a in set(powers):
        q=H@np.array([(1j*j/8)**r/factorial(r) for r in range(16)])
        t=(np.exp(1j*j*.5*(np.arange(5)*.25-.625))[:,None]*q[None,:]).ravel()
        T=np.stack((t.real,t.imag))
        if (j,a)==(1,0):T=np.vstack((T,np.ones(80)))
        fit=(L*W)@np.linalg.pinv(T*W)
        out[j,a]=np.column_stack([fit,L-fit@T])
    return out
def decode(src,q):
    k=q['key'];h=q['unit']
    L=np.cumsum(src[k+'l'],axis=0,dtype=np.int64)*h
    R=np.cumsum(src[k+'r'],axis=1,dtype=np.int64)*h
    return L@R
class Joint:
    def __init__(self,job):
        self.job=job;self.cfg=cfg=json.loads((DATA/f'config_{job}.json').read_bytes())
        self.lines=z=dict(np.load(DATA/f'line_{job}.npz'))
        self.order=order=z['order']
        w=z['weights'].sum(0); assert np.max(abs(z['w_ref']-w))<1.e-9
        ix=np.argsort(w.ravel())[::-1];ix=ix[w.ravel()[ix]>1.e-14]
        assert np.array_equal(order,ix[np.argsort(ix%8,kind='stable')])
        self.W=w.ravel()[order];self.a=np.sqrt(self.W)
        self.edge=np.arange(9,dtype=int)*481;assert len(self.W)==3848
        def centered(t):return (t-(w*t).sum(0)/w.sum(0)).ravel()[order]
        C=centered(z['omega_ref']@z['J'].T)
        D=centered(z['delta'])
        beta=np.sum(self.W*D*C)/np.sum(self.W*C*C)
        P=D-C*beta;H=np.linalg.norm(P*self.a)
        self.S=np.ascontiguousarray(np.column_stack((C,P/H)))
        self.speed=np.linalg.norm(C*self.a)
        self.limits=np.array(cfg['model']['limits'])
        assert np.max(abs(self.limits-np.array([50.+abs(beta)/2,H/2])))<2.e-12
        self.beta=beta;self.D=D
        self.raw_delta=z['delta'].ravel()[order]
        with np.load(DATA/f'cover_{job}.npz') as src:
            self.rows=np.stack([src[f'v{k}'][src[f'i{k}']]for k in range(22)]+[np.zeros(cfg['N'])],axis=-1)
        self.bounds=np.cumsum([0]+[p[2] for p in cfg['panels']])
        assert self.bounds[-1]==len(self.rows) and all(t[0]==1 for t in cfg['panels'])
    def restore(self):
        cfg=self.cfg;z=self.lines
        self.j=np.array([int(row['j']) for row in cfg['polynomial_data']])
        self.aord=np.array([int(row['a']) for row in cfg['polynomial_data']])
        self.mats=transforms(zip(self.j,self.aord))
        self.Y=[]
        with np.load(DATA/f'polys_{self.job}.npz') as src:
            for row in cfg['polynomial_data']:
                Y=decode(src,row).reshape(501,3,-1)
                self.Y.append((z['R']@Y).reshape(501*8,-1)[self.order])
            self.T={r['key']:decode(src,r)/self.a for r in cfg['correction_data']}
        assert all(np.isfinite(t).all() for t in self.T.values())
    def panel(self,p):
        i=p+32;c=150.125+.25*p
        A=[];B=[];err=np.zeros(len(self.W));mass=None
        for Y,j,a in zip(self.Y,self.j,self.aord):
            V=Y[:,i-9:i+11]@self.mats[j,a]
            x=V[:,0];y=V[:,1]
            if (j,a)==(1,0):
                mass=V[:,2]
                gap=abs(V[:,3:]).max(1)+((j/8)**16/factorial(16)+3.e-12)*(abs(x)+abs(y))+1.e-8
                x=x+2/(1+np.cos(.3125))*mass
            else:
                gap=abs(V[:,2:]).max(1)+((j/8)**16/factorial(16)+2.e-12)*(abs(x)+abs(y))+2.e-9
            scale=(c/251)**(2*a)
            err+=scale*gap+(((c+.625)/251)**(2*a)-scale)*(np.hypot(x,y)+gap)
            if (j,a)==(2,0):
                x=x+self.T['real2'][p]
                y=y+self.T['imag2'][p]
            A.append(x);B.append(y)
        L=np.column_stack([self.S,self.T['neutral'][p],mass])
        rr=np.vstack([err+np.maximum(self.T[f't{i}'][p],0) for i in range(3)])
        return np.column_stack(A),np.column_stack(B),L,rr
    def panel_rows(self,p):
        return self.rows[self.bounds[p]:self.bounds[p+1]]
    def demod(self,observed,t,k):
        """Raw complex sample shape 501x8. The reference has positive real amplitude."""
        assert observed.shape==(501,8) and 0<=t<=1024 and 0<=k<=8
        shift=self.limits*np.array([t/512-1.,k/4-1.])
        return (observed.ravel()[self.order]*np.exp(-1j*(self.raw_delta/2+self.S@shift))).reshape(8,481)
    def verify(self,quick=False):
        from contrast import summary,contrast
        from numba import njit
        self.restore()
        @njit(cache=False)
        def batch(rows,j,a,A,B,r,W,L,edge,X):
            q=np.empty((len(rows),5))
            for i in range(len(rows)):
                v,U=contrast(rows[i],j,a,A,B,r,W,L,edge)
                energy=0.
                for h in range(U.shape[0]):
                    x=0j
                    for k in range(U.shape[1]):x+=U[h,k].conjugate()*X[h,k]
                    energy+=abs(x)**2
                q[i,:3]=v[:3];q[i,3]=np.sqrt(energy);q[i,4]=rows[i,1]
            return q
        # Opposite grid's noiseless Kerr signal at the maximal assumed amplitude.
        z=self.lines
        trigger=1.05*np.sqrt(z['w_alt_at_ref'])*np.exp(1j*z['delta'])
        k=int(np.rint(512*(1+.5*self.beta/self.limits[0])))
        X=self.demod(trigger,k,8)
        stats=[];start=time.perf_counter()
        for p in range(400):
            q=self.panel_rows(p)
            if not len(q):continue
            if quick:q=q[::max(1,len(q)//3)]
            A,B,L,R=self.panel(p)
            for lev in range(3):
                use=q[q[:,-4]==lev]
                if len(use):stats.append(batch(use,self.j,self.aord,A,B,R[lev],self.W,L,self.edge,X))
            if (p+1)%100==0:print(self.job,p+1,sum(map(len,stats)),'supports',flush=True)
        a=np.vstack(stats)
        assert np.isfinite(a).all() and (quick or len(a)==len(self.rows))
        assert min(a[:,0])>=12.848 and max(a[:,1])<.0001 and max(a[:,2])<1.e-9
        assert max(a[:,3])<8.18
        return dict(job=self.job,all_rows=not quick,tested=len(a),min_raw=float(min(a[:,0])),
           largest_leak=float(max(a[:,1])),worst_unit_error=float(max(a[:,2])),
           shifted_Kerr_A105_clock=k,shifted_Kerr_A105_shape=8,shifted_Kerr_A105_max=float(max(a[:,3])),
           seconds=round(time.perf_counter()-start,2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Leave Python assertions enabled.')
    q=argparse.ArgumentParser();q.add_argument('--full',action='store_true')
    q.add_argument('--job',choices=['reference','dense','both'],default='both')
    args=q.parse_args()
    for j in (['reference','dense'] if args.job=='both' else [args.job]):
        m=Joint(j)
        print(json.dumps(m.verify(not args.full)),flush=True)
        del m
