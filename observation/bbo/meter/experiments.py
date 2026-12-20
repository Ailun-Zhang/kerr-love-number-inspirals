"""Independent noisy injections in the declared finite experiment. Monte Carlo is a code test."""
from meter import Receiver,static,table,here,np,sys
from continuous.sampler import Family
import itertools
def run(job='reference',mode='ideal',count=1024,seed=77459):
    r=Receiver(job,model=mode,radius=1.,minamp=12.)
    g=Family(job=job,model=mode,minamp=12.)
    rng=np.random.default_rng(seed)
    assert len(r.a)==g.n and np.max(abs(r.a-g.a))<1e-9
    assert abs(g.zeta-r.z)<1.e-12
    vertices=np.array(list(itertools.product([-1.,1.],repeat=5)))
    validation=[]
    for strength,sweep in g.data['pairs']:
        signal,err=g.phase(strength,sweep,registered=True)
        # Exact registered waveform from separate implicit observer-time solves.
        ang=signal-r.phi*strength
        for s in r.slices:
            ang[s]-=np.average(ang[s],weights=r.a[s]**2)
        orbital=np.linalg.norm(r.a*ang)
        assert orbital<=.131*abs(strength)+1.e-8
        for adverse in (False,True):
            nr=np.zeros(6);maxdev=0.
            median=[]
            for j in range(0,count,64):
                n0=min(64,count-j)
                k=rng.integers(0,32,size=n0)
                intrinsic=10.*vertices[k]
                clock=rng.choice([-50.,50.],size=n0)
                grid=rng.choice([0.,1.],size=n0)
                # seven free initial phases, and both clock extremes
                alpha=rng.uniform(-np.pi,np.pi,(n0,len(r.slices)))
                phase=alpha[:,r.order]+intrinsic@r.X.T+clock[:,None]*r.F+grid[:,None]*r.D+signal
                gain=.95
                mean=r.a*np.exp(1j*phase)
                # An admissible deterministic perturbation of norm 0.80 before gain.
                bias=0. if not adverse else (-.80 if strength>0. else .80)
                mean=mean*np.exp(1j*bias*r.u/r.a)
                observed=gain*mean+rng.standard_normal(mean.shape)+1j*rng.standard_normal(mean.shape)
                amp,ratio,ci,score=r.read(observed,True)
                true=g.static(strength)
                checked=r.read(gain*mean,True)[3]
                maxdev=max(maxdev,float(np.max(abs(checked-r.d*strength-bias))))
                nr+=np.array([np.sum((ci[:,0]<=true)&(ci[:,1]>=true)),
                            np.sum((ci[:,0]>=.95)&(ci[:,1]<=1.05)),
                            np.sum((ci[:,0]>1.)|(ci[:,1]<1.)),np.sum(score/r.d),
                            np.sum((score/r.d-strength)**2),np.sum(ci[:,1]-ci[:,0])])
                median.extend(ratio.tolist())
            assert maxdev<.02
            s,e,det,av,rm,width=nr/count
            row=dict(job=job,mode=mode,gamma=strength,sweep=sweep,extra=abs(bias),draws=count,
                    truth=true,cover=s,agreement=e,reject=det,mean_unclipped=av,rms_unclipped=np.sqrt(rm),
                    median_estimate=np.median(median),mean_interval_width=width,phase_norm=orbital,closure=maxdev)
            validation.append(row)
    return validation
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    allrows=[]
    for k,job in enumerate(('reference','dense')):
        for j,model in enumerate(('ideal','excise')):
            R=run(job,model,1024,77459+20*k+j)
            allrows.extend(R)
            print(job,model,'rows',len(R),'min coverage',min(r['cover']for r in R),
                   'Kerr precise',min(r['agreement']for r in R if r['gamma']==0.),
                   'C=1 rejected at full strengths',min(r['reject']for r in R if abs(r['gamma'])==1.),
                   'max closure',max(r['closure']for r in R),flush=True)
    table(here/'injections.csv',allrows)
    print('draws',sum(r['draws']for r in allrows))
