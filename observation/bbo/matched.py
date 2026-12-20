"""Two designs with the same carrier norm on the same eleven harmonics.
Run python -B matched.py in the bbo directory.
The source and orbital forcing are common to both designs. No observational data.
"""
import sys,os,json
from pathlib import Path
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from read_joint import Mixture,Joint

# Fixed candidates chosen from the noiseless model, not from the data.
# alpha,beta,theta_r,theta_phi,clock,e,cos(i),spin,log M,log q
CASES=((.02,.96,.00536308,.01303711,-.11202079,-.00258626,-.31323236,0.,-.29220503,.34004831),
       (-.02,-.90,-.00488284,-.01185036,.10183705,.00246744,.28660317,0.,.26844427,-.31115980))
def cap(s,e,err):
    a=ndtr(ndtri(.05)+err)
    t=brentq(lambda x:ndtr(x-s)-ndtr(-x-s)-a,0.,10.)
    return ndtr(ndtri(2.*ndtr(t)-1.)+e)

def compare(job):
    s=Joint(job)
    z=s.data
    M=4.925490947641267e-6*1.203635740014*1.4/3e-5
    f=np.abs(z['F'])/(2*np.pi*M)
    flat=(f>=.09)
    w=s.W
    cut=flat&(w>=144.)
    P=w[cut].sum()
    # Solve the discrete threshold first, then check the exact equation on its active set.
    low=f<.2
    power=lambda g:w/(1.+g*low)
    approx=brentq(lambda g:(lambda a:a[a>=144.].sum()-P)(power(g)),0.,1.,xtol=8.e-15)
    m=power(approx)>=144.
    g=w[low&m].sum()/(P-w[~low&m].sum())-1.
    assert abs(g-approx)<2.e-12 and np.array_equal(m,power(g)>=144.)
    assert np.max(abs(power(g)[m].sum()/P-1.))<2e-14
    y=Mixture(job,mode='matched',profile=(power(g),None,None))
    x=Mixture(job,mode='cut',profile=(w*flat,None,None))
    assert abs(x.q['rho']-y.q['rho'])<1.e-9 and abs(g-.447351)<.000001
    assert len(np.unique(y.lines))==11 and len(np.unique(x.lines))==11
    assert y.precise>.975 and y.coverage>.951 and y.info['lift_ok']
    assert y.info['direct']<1. and x.info['direct']<1.
    # A specific pair using exactly the same two shape mixtures as the time cutoff.
    cal=z['X'][cut];amp=np.sqrt(w[cut])
    theta=s.J[np.where(cut)[1]]
    vv=[];values=[]
    for alpha,beta,r,phi,tau,*labels in CASES:
        assert max(abs(np.array(labels)))<.35 and labels[2]==0
        mu=s.static(alpha,beta)
        assert mu-.00063>1.05 or mu+.00063<.95
        delta,radius=s.phase(alpha,beta,1.)
        off=theta@np.array([r,0.,phi])+z['F'][cut]*tau+cal@labels
        vv.append(amp*np.expm1(1j*(delta[cut]+off)))
        values.append(mu)
    direct=float(np.linalg.norm(s.wave[cut]))
    orbit=float(np.linalg.norm(amp*radius[cut]))
    U,V=vv
    half=np.linalg.norm(U-V)/2;mid=np.linalg.norm(U+V)/2
    nminus=np.linalg.norm(V)
    e=direct+orbit
    assert nminus<1.931 and half<1.998 and mid<.088 and e<.030 and cap(1.998,.088,.030)<.379
    assert nminus+e<.999+.968 and .968+e<1.
    answer=dict(job=job,raised_cut_hz=.09,added_power=g,common_snr=np.sqrt(P),
        n_cut=int(cut.sum()),n_noisy=int(m.sum()),minimum_distance_to_gate=float(np.min(abs(power(g)-144.))),
        d_cut=x.d,d_noisy=y.d,success_noisy=y.precise,coverage_noisy=y.coverage,sigma=y.sd,B=y.bias,
        slope_reserve=y.info['max_score'],lift=y.info['lift_separate'],bad=y.info['pbad'],
        t_width=y.width,direct_noisy=y.info['direct'],stationary=values,half=half,center=mid,dminus=nminus,
        direct_cut=direct,orbit=orbit,p_upper_noextra=cap(half,mid,e),p_upper_rounded=cap(1.998,.088,.030),p_upper_unit=.05)
    return answer
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    result=[compare(q)for q in ('reference','dense')]
    saved=json.loads((base/'tables'/'matched.json').read_text(encoding='utf8'))
    assert len(saved)==len(result)==2
    for row,old in zip(result,saved):
        assert set(row)==set(old) and row['job']==old['job']
        for k in row:
            if k!='job':
                assert np.allclose(row[k],old[k],atol=2.e-9,rtol=2.e-9),(k,row[k],old[k])
    print(json.dumps(result,indent=2,allow_nan=False))
