"""Compressed positive-test data and conversion to certified periodic arcs.
This module and all inputs are local. No orbital package or online asset is needed."""
import os, sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","NUMBA_NUM_THREADS","BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[k]="1"
sys.dont_write_bytecode=True
import numpy as np
from pathlib import Path
import math, json
from math import comb, factorial
from fractions import Fraction
ROOT=Path(__file__).resolve().parent
DATA=ROOT/"data"
def load(name):
    return json.loads((DATA/(name+".json")).read_text(encoding="utf8"))
def bernstein():
    # Columns give the degree-15 Bernstein control points of a Lagrange interpolant.
    nodes=np.arange(-7,9).tolist()
    matrix=[]
    for j in nodes:
        c=[Fraction(1)]
        for x in nodes:
            if x==j:continue
            d=[Fraction(0)]*(len(c)+1)
            for k,q in enumerate(c):
                d[k]-=x*q/(j-x)
                d[k+1]+=q/(j-x)
            c=d
        matrix.append([sum(c[p]*Fraction(comb(r,p),comb(15,p))for p in range(r+1)) for r in range(16)])
    return np.array(matrix,dtype=float)
def unpack(case,job):
    with np.load(DATA/f"{case}_{job}.npz",allow_pickle=False)as src:
        offset=src["offset"];values=src["vals"]
        groups=src["groups"].astype(float)
        coords=np.array([values[offset[i]+idx.astype("int64")] for i,idx in enumerate(src["coords"])])
        checks=src["checks"].astype(float)
    a=np.vstack([groups,coords,checks])
    assert np.isfinite(a).all()
    assert a.shape[0]==(13 if case=="free" else 15)
    return np.ascontiguousarray(a.T)
def operator_cache(parts,index,width,order_list,bern):
    # Map samples into sinusoidal coefficients and the Bernstein residual control polygon.
    extent=round(width/.25)
    n=2*extent+1
    half=width+.125/parts
    L=np.zeros((n+15,16*n))
    intervals=[];weights=[]
    H=np.array([[comb(r,k)/comb(15,k) if r>=k else 0. for k in range(16)]for r in range(16)])
    for row,u in enumerate(range(-extent,extent+1)):
        a=max(index-extent*parts-u*parts,0)/parts
        b=min(index+1+extent*parts-u*parts,parts)/parts
        X=np.zeros((16,16))
        for j in range(16):
            f=np.array([comb(j,k)*b**k*(1-b)**(j-k) for k in range(j+1)])
            g=np.array([comb(15-j,k)*a**k*(1-a)**(15-j-k) for k in range(16-j)])
            X[:,j]=np.convolve(f,g)
        assert abs(X.sum(axis=0)-1).max()<1.e-13
        L[row:row+16,16*row:16*(row+1)]=bern@X
        intervals.append(((u+a-(index+.5)/parts)*.25,(b-a)*.25))
        weights.extend([math.sqrt(b-a)]*16)
    wt=np.array(weights)
    wt[0]=wt[-1]=math.sqrt(1+.2*(half*8*16))
    mats={}
    for j in set(order_list):
        b=.5*j
        z=np.hstack([np.exp(1j*b*u)*(H@np.array([(1j*b*h)**r/factorial(r)for r in range(16)])) for u,h in intervals])
        D=np.stack((z.real,z.imag))
        fit=(L*wt)@np.linalg.pinv(D*wt)
        mats[j]=(np.column_stack([fit,L-fit@D]),(.25*b)**16/factorial(16)+2.e-12)
    return mats

class Bank:
    def __init__(self,job):
        self.job=job
        self.bern=bernstein();self.maps={}
        with np.load(DATA/f"modes_{job}.npz",allow_pickle=False)as src:
            J=src["active"].astype(float)
            w=src["per_mission"].sum(axis=0)
            assert np.max(abs(w-src["nominal"][:,src["idx"]]))<1.e-9
            omega=src["omega"]@J.T
            phase=src["phases"]@J.T
        idx=np.argsort(w.ravel())[::-1]
        idx=idx[w.ravel()[idx]>1.e-14]
        idx=idx[np.argsort(idx%len(J),kind="stable")]
        self.edges=np.r_[0,np.cumsum(np.bincount(idx%len(J),minlength=len(J)))]
        self.weights=w.ravel()[idx]
        self.rho=np.sqrt(w.sum())
        def centered(A):
            return (A-np.sum(w*A,axis=0)/w.sum(axis=0)).ravel()[idx]
        om=centered(omega);V=centered(phase)*5.e-6
        self.speed=np.sqrt(np.sum(om**2*self.weights))
        shift=(om*self.weights)@V/self.speed**2
        V-=shift*om
        self.norm=np.sqrt(np.sum(self.weights*V**2))
        self.time_shift=shift
        self.shapes=np.column_stack((om,V/self.norm))
        assert self.speed<13.35 and self.norm<231.25 and abs(self.time_shift)<21.
        assert np.max(abs(self.shapes.T@(self.shapes*self.weights[:,None])-np.diag([self.speed**2,1.])))<1.e-10
        config=load("lag_"+job)
        self.compression=config["total_compression_penalty"]
        assert self.compression<1.e-7
        expected=sum(t["over_observed"] for t in config["transfer"])*np.linalg.norm(self.bern,ord=1)
        assert abs(expected-self.compression)<1.e-13
        self.errors=config["source"]["total"]
        self.direct=.18
        self.Y=[]
        self.j=np.array([t["j"] for t in config["transfer"]],int)
        self.a=np.array([t["a"] for t in config["transfer"]],int)
        with np.load(DATA/f"lag_{job}.npz",allow_pickle=False)as pack:
            for row in config["transfer"]:
                tag=row["key"]
                U=pack[tag+"_left"].T
                B=pack[tag+"_right"]*row["quantum"]
                dyn=(U@B).reshape(501,3,-1)
                self.Y.append(np.ascontiguousarray((J[None,:,:]@dyn).reshape(w.size,-1)[idx]))
        assert len(self.Y)==len(self.a)==len(self.j)
    def panel(self,case,parts,index):
        width=.25 if case=="mass" else .5
        half=width+.125/parts
        key=(case,parts,index%parts)
        if key not in self.maps:
            self.maps[key]=operator_cache(parts,index%parts,width,self.j,self.bern)
        center=142.+(index+.5)*.25/parts
        lo=index//parts-7-round(width/.25)
        n=16+2*round(width/.25)
        A=[];B=[];gap=np.zeros(len(self.weights))
        for t,(r,a) in enumerate(zip(self.j,self.a)):
            op,eps=self.maps[key][r]
            fit=self.Y[t][:,lo:lo+n]@op
            p=fit[:,0];q=fit[:,1]
            R=np.max(abs(fit[:,2:]),axis=1)+eps*(abs(p)+abs(q))+2.e-9
            s=(center/251)**(2*a)
            ds=((center+half)/251)**(2*a)-s
            gap+=s*R+ds*(np.hypot(p,q)+R)
            A.append(p);B.append(q)
        A=np.stack(A,axis=1);B=np.stack(B,axis=1)
        if case=="mass":
            powers=1-self.a.astype(float)
            dv=np.maximum(abs((1+5.e-6)**powers-1.),abs((1-5.e-6)**powers-1.))
            gap+=np.hypot(A,B)@dv+gap*dv.max()
        return A,B,gap
