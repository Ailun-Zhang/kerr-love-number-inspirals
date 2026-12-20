"""Recompute 32 displaced Kerr and echo-response diagnostics from compact inputs.
The receiver is reconstructed by SVD independently of the pivoted-QR implementation.
Run python -B verify.py. Assertions must remain enabled.
"""
import csv,math,hashlib,os
from pathlib import Path
from itertools import product
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from scipy.interpolate import make_interp_spline,PchipInterpolator
from scipy.special import roots_legendre
root=Path(__file__).resolve().parent
def load(name):
    with np.load(root/(name+'.npz'),allow_pickle=False)as f:return dict(f)
def table(rows,p):
    with p.open('w',encoding='utf-8',newline='') as f:
        wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
def noise(f):return (5/8)*(2.e-49*f*f+4.58e-49+1.26e-51*f**(-4))
def integral(fn,a,b,n=14):
    x,w=roots_legendre(n);width=b-a
    points=a[:,None]+.5*width[:,None]*(1+x)[None,:]
    q=fn(points.ravel()).reshape(len(a),n,-1)
    return .5*width[:,None]*np.einsum('ijn,j->in',q,w)
class Meter:
    def __init__(self,P,view,model):
        self.view=view;self.model=model
        W=P[view]*(P['excise'][:,None] if model=='excise'else 1.)
        self.i=W>=144
        self.a=np.sqrt(W[self.i])
        self.line=np.where(self.i)[1];self.D=P['D'][self.i]
        self.phi=P['template'][self.i]
        self.ids=[np.flatnonzero(self.line==k)for k in np.unique(self.line)]
        constants=np.column_stack([self.line==k for k in np.unique(self.line)])
        H=self.a[:,None]*np.column_stack([constants,P['F'][self.i],self.D,P['X'][self.i]])
        U,s,_=np.linalg.svd(H/np.linalg.norm(H,axis=0),full_matrices=False)
        assert s[-1]>1.e-7
        y=self.a*self.phi;z=y-U@(U.T@y)
        self.d=np.linalg.norm(z);self.u=z/self.d
        assert np.linalg.norm(self.u@H)<1.e-7
    def centered(self,x):
        z=x.copy()
        for k in self.ids:z[k]-=np.average(z[k],weights=self.a[k]**2)
        return z
    def score(self,x):
        d=np.angle(np.exp(1j*(x-.5*self.D)))
        for k in self.ids:d[k]=np.unwrap(d[k])
        return (self.a*d)@self.u
class Labels:
    def __init__(self,P,k):
        self.P=P;self.tag=P['tags'][k];self.x=1.e-5*np.array([1 if s=='p'else -1 for s in self.tag])
        u=P['u'][0];assert np.allclose(u,.036*np.arange(21),rtol=0.,atol=1.e-12)
        assert np.max(abs(u-P['u'][k]))<1.e-12
        assert abs(P['orbit'][k,0,[2,3,0]]-P['orbit'][0,0,[2,3,0]]-self.x).max()<1.e-11
        self.grid=u;self.k=k
        sp=lambda a:make_interp_spline(u,a,k=5)
        self.lk=sp(np.log(P['v'][k,:,2]/P['v'][0,:,2]))
        self.dk=sp((P['freq'][k]-P['freq'][0])*np.exp(1.5*u[:,None]))
        self.lt=make_interp_spline(P['k0'],P['lT0'],k=5)
        self.of=make_interp_spline(P['k0'],P['f0']*np.exp(1.5*P['k0'][:,None]),k=5)
        self.base=np.vstack([np.zeros((1,4)),np.cumsum(integral(self.change,u[:-1],u[1:]),axis=0)])
        self.rk=abs(self.base-(P['state'][k,:,2:]-P['state'][0,:,2:])).max()
        self.ampdata=[]
        for j in (0,k):
            w=P['freq'][j]@P['J'].T
            rms=8*P['fi'][j]/w**2
            sight=np.sum(abs(P['pol'][j])**2,axis=2)+P['missing'][j]
            assert abs(np.sum(abs(P['sph'][j])**2,axis=2)+P['missing'][j]-rms).max()<1.e-9
            self.ampdata.append((PchipInterpolator(u,rms),make_interp_spline(u,rms,k=1),make_interp_spline(u,sight,k=1),
                 make_interp_spline(u,P['pol'][j],k=3),make_interp_spline(u,P['sph'][j],k=3)))
    def T(self,u):return -np.exp(self.lt(u)+4*u)
    def O(self,u):return self.of(u)*np.exp(-1.5*u[:,None])
    def O1(self,u):return (self.of(u)+self.dk(u))*np.exp(-1.5*u[:,None])
    def primary(self,u):
        T=self.T(u);return np.column_stack((T,T[:,None]*self.O(u)))
    def change(self,u):
        dT=self.T(u)*np.expm1(self.lk(u))
        dO=self.dk(u)*np.exp(-1.5*u[:,None])
        return np.column_stack([dT,dT[:,None]*self.O(u)+(self.T(u)+dT)[:,None]*dO])
    def cum(self,x):
        idx=np.clip(np.searchsorted(self.grid,x)-1,0,19)
        assert x.min()>=0 and x.max()<.72
        return self.base[idx]+integral(self.change,self.grid[idx],x)
    def solve(self,dm,dr):
        P=self.P;q=P['q'];u=P['U'];m=dm*1.e-6;r=dr*1.e-6
        target=P['T0']*np.expm1(r-m);x=u.copy()
        for _ in range(6):
            total=self.cum(x)+integral(self.primary,u,x)
            res=total[:,0]-target
            x-=res/(self.T(x)*np.exp(self.lk(x)))
        assert abs(res).max()<1.e-10
        angle=(P['P0']*np.expm1(-r)+total[:,1:]*np.exp(-r))/q
        self.phase=angle@P['J'].T
        self.estimated=P['X']@np.r_[self.x*1.e6,dm,dr]
        self.F1=(self.O1(x)@P['J'].T)*np.exp(-m)
        factor=2*np.pi*float(P['tmass'])
        self.amplitudes={}
        for v in ['rms','fixed']:
            power=[];shape=[]
            for (h,y)in zip(self.ampdata,(u,x)):
                power.append(h[0](y)*(h[2](y)/h[1](y) if v=='fixed'else 1.))
                s=h[3 if v=='fixed'else 4](y)
                shape.append(s/np.maximum(1.e-90,np.linalg.norm(s,axis=2)[:,:,None]))
            gain=np.exp(m+r)*np.sqrt(power[1]/power[0]*noise(P['F']/factor)/noise(self.F1/factor))
            # The real carrier is written with exp(+i Phi), conjugating the
            # stored positive-omega emission coefficient.
            c=(shape[0]*shape[1].conj()).sum(axis=2)
            ort=gain*np.linalg.norm(shape[1]-np.conj(c)[:,:,None]*shape[0],axis=2)
            self.amplitudes[v]=(gain,np.angle(c),ort)
def static(chi,E):
    d=np.sqrt(1-chi*chi)
    p=-chi/(1+d);k=d/(2*(1+d))
    H=np.prod([(p+1j*i*k)/(p-1j*i*k) for i in (1,2)])
    phase=chi/(1+d)*(1+d+2*np.log(d))
    z=np.exp(-2j*phase)*H*np.sinc(.5*p/np.pi)**6*(E['q']@np.exp(1j*p*E['t']))
    return np.array([np.real((1-s*z)/(1+s*z))for s in (1,-1)])
def check(job,save=False):
    P=load('orbits');E=load('shifts')
    assert np.array_equal(P['tags'][1:],E['tags'])
    reference=static(.8,E)
    assert np.max(abs(reference[:,0]-[.947419652794,1.055498476362]))<1.e-11
    assert np.max(abs(reference[:,1]-reference[:,0]))<1.e-12
    receivers={(v,m):Meter(P,v,m)for v in ('rms','fixed')for m in ('ideal','excise')}
    output=[]
    for i,tag in enumerate(E['tags']):
        K=Labels(P,i+1)
        ratio=static(P['orbit'][i+1,0,0],E)
        assert np.max(abs(ratio-reference))<.00063
        for j,(dm,dr)in enumerate(product([-10,10],repeat=2)):
            K.solve(dm,dr)
            for vi,view in enumerate(['rms','fixed']):
                for mi,mode in enumerate(['ideal','excise']):
                    r=receivers[view,mode];g,em,ort=[z[r.i]for z in K.amplitudes[view]]
                    proj=np.sqrt(np.maximum(0.,g**2-ort**2))
                    a=r.a
                    row=dict(tag=tag,dm=dm,dr=dr,view=view,mode=mode,count=len(a),C200_plus=ratio[0,0],C200_minus=ratio[1,0],C238_plus=ratio[0,1],C238_minus=ratio[1,1],
                        min_gain=proj.min(),max_gain=proj.max(),amp_norm=np.linalg.norm(a*(g-1)),
                        orthogonal=np.linalg.norm(a*ort),emission=np.linalg.norm(a*em),rk_state=K.rk,
                        min_frequency=K.F1[r.i].min()/(2*np.pi*float(P['tmass'])))
                    for clock in [-50,0,50]:
                        true=(K.phase+K.F1*clock)[r.i]+em
                        linear=(K.estimated+P['F']*clock)[r.i]
                        err=r.centered(true-linear)
                        def put(label,x):row[label]=max(row.get(label,0.),abs(float(x)))
                        put('carrier_phase',np.linalg.norm(a*err))
                        put('carrier_estimate',r.score(true)/r.d)
                        put('carrier_total',np.linalg.norm(a*np.sqrt((1-proj)**2+proj*err**2+ort**2)))
                        for c in [0,1]:
                            name=('c200_'if c==0 else'c238_')
                            cap=E['cap'][i,j,vi,mi,c,1]
                            put(name+'direct',cap)
                            for lam in range(3):
                                for side in range(2):
                                    sign=1-2*side
                                    delta=(E['delta'][i,j,lam,side,c]@P['J'].T)[r.i]
                                    ref=(E['ref'][lam,side,c]@P['J'].T)[r.i]
                                    put(name+'wave_change',np.linalg.norm(a*np.expm1(1j*delta)))
                                    put(name+'centered_change',np.linalg.norm(a*r.centered(delta)))
                                    put(name+'meter_change',(r.u*a)@delta/r.d)
                                    received=true+ref+delta
                                    e=r.centered(received-linear-sign*r.phi)
                                    put(name+'projection_phase',np.linalg.norm(a*e))
                                    put(name+'floor_and_direct',np.linalg.norm(a*np.hypot(e,np.maximum(0.,1.-proj)))+cap)
                                    put(name+'combined',np.linalg.norm(a*np.sqrt((1-proj)**2+proj*e**2+ort**2))+cap)
                                    observed=r.score(received)/r.d
                                    assert abs(r.d*(observed-sign)-(r.u*a)@e)<1.e-6
                                    put(name+'estimate_error',observed-sign)
                                    put(name+'amplitude',observed)
                    assert row['min_frequency']>.2 and row['min_gain']>.9992
                    assert row['carrier_total']<.442 and row['c200_combined']<.52
                    assert row['c238_amplitude']<.006
                    output.append(row)
    assert len(output)==128
    if save:table(output,root/'results.csv')
    else:
        old=list(csv.DictReader((root/'results.csv').open()))
        assert len(old)==len(output)
        for a,b in zip(old,output):
            for k,v in b.items():
                if isinstance(v,str):assert v==a[k]
                else:assert abs(float(a[k])-v)<2.e-6,(k,v,a[k])
    for name in ['rms','fixed']:
        rows=[x for x in output if x['view']==name]
        for key in ['carrier_phase','carrier_total','carrier_estimate','c200_wave_change','c200_meter_change',
                    'c200_combined','c200_floor_and_direct','c200_estimate_error','c238_amplitude']:
            print(name,key,format(max(r[key]for r in rows),'.10g'))
    print('PASS:',len(output),'rows; 8 displaced trajectories x 4 mass pairs x 2 views x 2 readout masks')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python with assertions enabled')
    import sys
    if '--save'not in sys.argv:
        for line in (root/'SHA256SUMS').read_text().splitlines():
            h,file=line.split('  ',1)
            assert hashlib.sha256((root/file).read_bytes()).hexdigest()==h,file
    check('reference',save='--save'in sys.argv)

