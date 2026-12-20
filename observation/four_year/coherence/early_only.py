"""Early-arc counterexample. Run next to the other diagnostics or point at an
existing response directory: python -B early_only.py /path/to/response
Requires NumPy and SciPy. The source remainder ledger is an archived input.
"""
from pathlib import Path
import os,sys,json
from math import comb
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
import numpy as np
from scipy.special import ndtr,ndtri
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'response'
data=root/'data'
def read(key):return json.loads((data/(key+'.json')).read_text(encoding='utf-8'))
q1,q2=.04385,-.05615
p0=-.5;k=3/16
H=np.prod([(p0+1j*j*k)/(p0-1j*j*k) for j in (1,2)])
zeta=np.exp(-1j*(1.6+2*np.log(.6)))*H*(q1*np.exp(181.5j*p0)+q2*np.exp(182.5j*p0))
C=(1-abs(zeta)**2)/abs(1+zeta)**2
assert abs(q1)+abs(q2)<=.100000000000001 and C>1.0502
print('C22',C,'zeta',zeta)
def response(job):
    g=np.zeros(1503)
    lag=read('lag_'+job)
    with np.load(data/f'lag_{job}.npz',allow_pickle=False) as pack:
        for row in lag['transfer']:
            j=row['j'];a=row['a'];key=row['key']
            h=np.zeros(465)
            for l in range(j+1):
                # l long flights, j-l short ones. The tabulation is for the mean flight time.
                t=181.5+l/j; coeff=comb(j,l)*(q1/.1)**(j-l)*(q2/.1)**l
                u=(t-lag['delay_origin'])/lag['delay_step']
                ii=int(u)+np.arange(-7,9)
                L=np.array([np.prod((u-ii[ii!=x])/(x-ii[ii!=x])) for x in ii])
                assert abs(L.sum()-1)<1.e-11
                h[ii]+=coeff*(t/251.)**(2*a)*L
            g+=pack[key+'_left'].T@((pack[key+'_right']*row['quantum'])@h)
    source=lag['source']
    err=sum(r['error']+(0 if r['keep'] else r['upper']) for r in source['rows'])
    net=(err+source['alpha_tail']+source['tail'])*lag['transfer_nominal']
    compression=sum(r['error_nominal'] for r in lag['transfer'])*lag['bernstein_l1']
    assert abs(compression-lag['penalty_nominal'])<1.e-10
    budget=net+source['numerical']+compression
    assert lag['transfer_nominal']<=source['net_factor'] and budget<.187
    return g.reshape(501,3),budget
for job in ('reference','dense'):
    g,budget=response(job)
    with np.load(data/f'modes_{job}.npz',allow_pickle=False) as src:
        J=src['J'].astype(float);w=src['nominal'];omega=src['omega']
        first=np.where(w.sum(axis=1)==0.)[0][0]
        assert first==106
        g=g[:first];w=w[:first];omega=omega[:first]
        # One preselected offset for both grids, phases linked to the three orbital angles.
        phase=np.array([.26292,.21846,.19464])
        d=(g+phase-12.9114*omega)@J.T
        linked=np.linalg.norm(np.sqrt(w)*(2*np.sin(d/2)))
        # One relative clock for all harmonics, independent constant phases within each harmonic.
        d=(g-12.905*omega)@J.T
        d-=np.angle((w*np.exp(1j*d)).sum(axis=0))
        free=np.linalg.norm(np.sqrt(w)*(2*np.sin(d/2)))
        assert linked<.785 and free<.731
        # Complete original model has extra direct radiation, norm <=.18 over its entire record.
        print(job,'N',len(J),'rho',np.sqrt(w.sum()),'remainder budget',budget)
        print('D linked / free',linked,free,'uniform-budget ceilings',ndtr(ndtri(.05)+np.array([linked,free])+.187+.18))
print('PASS for the two finite early-only experiments. No changes to source data.')

