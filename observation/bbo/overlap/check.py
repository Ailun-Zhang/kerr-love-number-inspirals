"""Rebuild the local, frozen, real-scalar carrier experiment up to the statistical-kit boundary."""
import os,sys
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
from pathlib import Path
from types import SimpleNamespace
import argparse,json,time,math,csv,hashlib
import numpy as np
from scipy.interpolate import PchipInterpolator
from score import Score,family
ROOT=Path(__file__).resolve().parent
SECONDS=4.925490947641267e-6
GPC=3.0856775814913673e25/299792458.
def power(tr,J,knots,raw,cut=.05):
    P=np.empty((501,len(J)))
    q=float(tr.q);mu=float(tr.mu);M=mu/q
    for i in range(0,len(J),512):
        sl=slice(i,min(len(J),i+512))
        x=np.maximum(0.,PchipInterpolator(knots,raw[:,sl])(tr.u))
        f=abs(tr.omega@J[sl].T)/(2*np.pi*M*SECONDS)
        yes=(f>=cut)&(f<=10.)
        w=np.zeros_like(f)
        v=f[yes];w[yes]=1./((2.e-49*v*v+4.58e-49+1.26e-51*v**-4)*(5/8))
        P[:,sl]=x*((mu*SECONDS/GPC)**2*M/1.e6*tr.dt)[:,None]*w
    return P
def load(job):
    u=Score()
    u.job=job;u.cut=.05
    tr=u.track=SimpleNamespace(**dict(np.load(ROOT/f'carrier_{job}.npz')))
    u.J=tr.J.astype(float)
    u.A=tr.A;u.D=tr.D;u.V=tr.V;u.F=tr.omega@u.J.T
    u.labels=family(u.J)
    u.W=power(tr,u.J,tr.knots,tr.power)
    return u
def quick(job,stress):
    u=load(job)
    data=dict(np.load(stress/f'window_{job}_0.16_1_0.005.npz'))
    z=dict(np.load(stress/f'stress_{job}.npz'))
    assert np.array_equal(data['J'],u.J[data['index']]) and np.array_equal(data['J'],z['J'])
    assert np.allclose(u.W[:,data['index']],data['W'],atol=1.e-8,rtol=1.e-11)
    ideal=u.run('tri23_7',b=1.5,h=5.55)
    assert ideal['nrows']==3598 and ideal['split']==0 and 8.9692<ideal['combined']<8.9695
    for k,limit in [(32,.05),(14,1.)]:
        q=data['record'][list(data['methods']).index(k)]
        w=q[:,:,0]**2*data['W']*(q[:,:,1]<=limit)
        assert np.array_equal(w>=144,z[f'active{k}'])
        assert np.allclose(w,z[f'W{k}'],atol=1.e-8,rtol=1.e-11)
        assert np.array_equal(q[:,:,1],z[f'local{k}'])
    print(job,'ideal distance',ideal['combined'],'registered 32/14 masks',z['active32'].sum(),z['active14'].sum(),flush=True)
    return u,data,z
def compute(args,job):
    from operators import Carrier,gram_cross,opnorm,map_rows
    u,d,z=quick(job,args.stress)
    C=Carrier(u)
    cells=d['epochs'];labels=d['index'];keep=u.labels['tri23_7']
    target=(u.W>=144)&keep[None,:]
    lut=np.cumsum(keep)-1
    assert np.array_equal(cells,np.flatnonzero(target.any(axis=1)))
    a0=0.;noise=0.;drift=0.;offset=0.;ready=time.perf_counter()
    high=args.high and job=='reference';totals={k:np.zeros_like(d['W'])for k in (14,32)}
    if high:
        extra=dict(np.load(ROOT/'high_m.npz'))
        J=extra['J']
        assert extra['m8_error']<1.e-7 and J.shape==(17550,3) and min(J[:,2])==9
        wide=np.sqrt(power(u.track,J,extra['knots'],extra['power']))
        assert abs(np.linalg.norm(wide)-106.34)<.001
        C.j=np.vstack([C.j,J]).astype(int);C.w=abs(C.j).max(0)
        C.origin=2*C.w;C.shape=4*C.w+1
    cases=[]
    for tick,i in enumerate(cells):
        if not args.full and tick%47 and i not in (138,431,432,433,500):continue
        main=np.flatnonzero(target[i]);n=len(main)
        others=np.flatnonzero((u.W[i]>0)&~target[i])
        allj=np.r_[main,others];a=np.sqrt(u.W[i,allj])
        small=gram_cross(C,i,main,allj,.16)
        priority=a*opnorm(small)
        order=np.r_[np.arange(n),n+np.argsort(-priority[n:])[:32]]
        assert np.array_equal(allj[order],u.track.neighbors[tick,:n+32])
        H=np.vstack([small,gram_cross(C,i,allj[order[n:]],allj,.16)])
        if i in (0,138,431,432,433,500):
            drift=max(drift,abs(H-gram_cross(C,i,allj[order],allj,.16,2)).max())
        if high:
            big=np.flatnonzero(wide[i]>1.e-8)
            tail=np.sqrt(2.)*np.sum(wide[i,wide[i]<=1.e-8])
            T=gram_cross(C,i,allj[order],len(u.J)+big,.16)
        for k in (32,14):
            m=n+k
            gain,leak,quad,F,_=map_rows(H[:2*m],order[:m],n,a,.005)
            q=d['record'][list(d['methods']).index(k),i,lut[main]]
            a0=max(a0,np.max(abs(gain-q[:,0])))
            offset=max(offset,np.max(abs(leak-q[:,1])))
            # The true noise uses the squared taper, which is pointwise no larger than the taper.
            indices=np.column_stack([2*order[:m],2*order[:m]+1]).ravel()
            G=H[:2*m,indices]
            noise=max(noise,np.linalg.eigvalsh(F@(.5*(G+G.T)+2*m*1.e-9*np.eye(2*m))@F.T).max())
            if high:
                Jx=F@T[:2*m]
                err=2*np.sqrt(m)*1.e-9*np.linalg.norm(F.reshape(n,-1),axis=1)*wide[i,big].sum()
                totals[k][i,lut[main]]=np.array([opnorm(Jx[2*z:2*z+2])@wide[i,big] for z in range(n)])+tail+err
        cases.append(int(i))
        if tick%100==0:print(job,tick,'elapsed',round(time.perf_counter()-ready,2),flush=True)
    assert a0<1.e-7 and offset<1.e-7 and drift<1.e-9 and noise<1.
    record=dict(job=job,epochs=len(cases),gain=a0,leak=offset,drift=drift,covariance_eigenvalue=noise,seconds=time.perf_counter()-ready)
    if high:
        for key in (14,32):
            active=z['active'+str(key)]
            extra=totals[key][active]
            combined=extra+z['local'+str(key)][active]
            assert np.linalg.norm(extra)<.021 and max(combined)<(.05 if key==32 else 1.)
            record[str(key)]=dict(high_norm=np.linalg.norm(extra),combined_max=max(combined))
    print(json.dumps(record),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser()
    p.add_argument('--stress',type=Path,default=ROOT.parent/'joint')
    p.add_argument('--full',action='store_true')
    p.add_argument('--quick',action='store_true')
    p.add_argument('--high',action='store_true')
    p.add_argument('--job',choices=['reference','dense','both'],default='both')
    args=p.parse_args()
    if (ROOT/'SHA256SUMS').exists():
        for line in (ROOT/'SHA256SUMS').read_text(encoding='ascii').splitlines():
            digest,name=line.split('  ',1)
            assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    for job in (['reference','dense'] if args.job=='both' else [args.job]):
        if args.quick:quick(job,args.stress)
        else:compute(args,job)
    print('PASS')
