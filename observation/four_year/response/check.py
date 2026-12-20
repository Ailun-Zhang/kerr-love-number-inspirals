"""Fast, offline audit of frozen thresholds, error allowances and analytic constants.
Python standard library only. Use orbit.py, smooth.py and scores.py for the independent numerical replay."""
from pathlib import Path
from decimal import Decimal as D,getcontext
from statistics import NormalDist
from math import pi, exp, sin, log, sqrt, hypot
import csv,json,hashlib,cmath
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
getcontext().prec=75
def load(name):
    return json.loads((DATA/(name+'.json')).read_text(encoding='utf8'))
def digest():
    records=(ROOT/'SHA256SUMS').read_text(encoding='utf8').splitlines()
    for line in records:
        h,n=line.split('  ',1)
        p=(ROOT/n).resolve()
        assert ROOT in p.parents and hashlib.sha256(p.read_bytes()).hexdigest()==h,n
    return len(records)
def sf16(radius,shift,K=512):
    # Chi_16(d) survival. K is a Poisson mixture cutoff, tail summed by a geometric upper bound.
    a=radius*radius/2
    h=shift*shift/2
    assert h<K
    cond=term=(-a).exp()
    for j in range(1,8):term*=a/j;cond+=term
    weight=(-h).exp();v=weight*cond
    for i in range(1,K+1):
        term*=a/(i+7);cond+=term
        weight*=h/i;v+=weight*cond
    error=weight*h/(K+1)/(1-h/(K+2))
    assert error<D('1e-85')
    return v,error

def inline(name,n,m,alt,k,r):
    p,e=sf16(D(r),D(alt))
    q,d=sf16(D(r),D(k))
    upper=D(m)*(1-p)+D('1e-14')
    lower=1-D(n)*(q+d)-D('1e-14')
    assert upper<D('.05') and lower>D('.95')
    print(f"{name:27}  r={r:>5}    false narrow <= {float(upper)+1.e-9:.9f}    Kerr success >= {float(lower)-1.e-9:.9f}")
    return float(lower)
def evidence():
    report=load('evidence')
    for job in ('reference','dense'):
        L=load('lag_'+job)
        cls=L['source']
        assert cls['degree']==5
        trunc=sum(a['error']+(0. if a['keep'] else a['upper'])for a in cls['rows'])
        assert abs(trunc-cls['interpolation_loss'])<1.e-10
        bound=(cls['tail']+cls['alpha_tail']+trunc)*cls['net_factor']+cls['numerical']
        assert abs(bound-cls['total'])<1.e-10
        assert cls['score_factor']<=cls['net_factor']
        penalty=sum(row['over_observed'] for row in L['transfer'])*L['bernstein_l1']
        assert penalty<1.e-7 and abs(penalty-L['total_compression_penalty'])<1.e-13
        for mode in ('free','mass'):
            b=load(mode+'_'+job)
            a=b['screen'];o=b['archive_replay']
            assert a['N']==o.get('N',o.get('tested'))
            assert a['N']<=(92222 if mode=='free'else 390000)
            assert o.get('bad',0)==0 and o.get('after_guard',o.get('replay_margin'))>=a['g']
            if mode=='free':
                assert a['g']==12 and a['clock_slope']*50/1024<.652
            else:
                assert a['g']==18 and a['model']['limits'][1]<231.25 and a['model']['limits'][0]<71.
        d=report[job]['direct']
        def rescale(row):
            v=float(row['muTV']);r=float(row['maxR'])
            return float(row['upper_any_kernel'])*(.10/v)*(1-v*r)/(1-.10*r)
        assert max(rescale(row)for row in d)<.18
        print(job,'lag reconstruction allowance',format(penalty,'.3g'),'phase budget',round(bound,7))
    for e,m,w in zip(report['retimed_echo'],report['retimed_weights'],report['weights']):
        assert e['job']==m['job']==w['job']
        assert e['derivative_replay']<1.e-11 and e['age_response_bound']*1.0000045<2.739
        assert m['clock_margin']<m['old_clock_margin'] and m['eff_scale']<5.e-6
        assert m['direct_cap']<.18 and m['all_shape']<.043 and w['total']<.03
        cost=e['absolute_kerr_curvature']*1.0000045+m['all_shape']+m['eta_residual_max']
        assert cost<1.01 and cost+2.739<3.75
    for n,k,b in [(257,65,5.174),(1025,257,1.294),(1459,357,.920)]:
        assert hypot(71*13.35/(n-1),231.25/(k-1))<b
    print('FREE, MASS and AGE fixed-threshold guarantees')
    inline('FREE .5, A=1, b=0',92222,1025,'12','.652','8.83')
    inline('FREE .5, A=1, b=.5',92222,1025,'11.5','1.152','8.36')
    inline('FREE .5, A=.95-1.05',92222,1025,'11.4','.6846','8.27')
    inline('MASS .25, A=1, b=1',390000,257*65,'16.95','6.224','12.9')
    inline('MASS .25, D=.75-1.25',390000,1025*257,'13.85','2.276','9.4')
    inline('AGE .25, A=1, b=0',390000,1025*257,'14.2','2.32','9.7')
    inline('AGE .25, A=1, b=.5',390000,1459*357,'13.7','2.46','9.14')
    a=report['static'];q=a['q'];t=a['t']
    assert len(q)==len(t)==47 and abs(sum(map(abs,q))-.09899971)<1.e-13
    assert t==list(range(154,247,2))
    d=.6;k=d/(2*(1+d));p=-.5
    h=(p+1j*k)/(p-1j*k)*(p+2j*k)/(p-2j*k)
    z=cmath.exp(-1j*(1+d+2*log(d)))*h*sum(b*cmath.exp(1j*p*u)for b,u in zip(q,t))*(sin(p/2)/(p/2))**6
    ratio=lambda x:(1-abs(x)**2)/abs(1+x)**2
    assert abs(ratio(z)-a['C_P'])<1.e-11 and abs(ratio(-z)-a['C_N'])<1.e-11
    print('SMOOTH 49M   static ratios',format(ratio(z),'.13f'),format(ratio(-z),'.13f'))
    nd=NormalDist()
    for mode,hcap,ecap,rmax in [('mesh',1.034,.042,.194),('mesh_clean',1.109,.047,.195)]:
        quick=nd.cdf(nd.inv_cdf(nd.cdf(nd.inv_cdf(.05)+rmax)*exp(hcap**2/2))+ecap)
        assert quick<.147
        ub=0.
        for job in ['reference','dense']:
            rows=report[job][mode]
            assert len(rows)==12
            for i,r in enumerate(rows):
                assert abs(float(r['lo'])-i/12)<1.e-10 and abs(float(r['hi'])-(i+1)/12)<1.e-10
                a,b,c=[float(r['gram'+x])for x in ('11','12','22')]
                assert sqrt((a-2*b+c)/4)<hcap and sqrt((a+2*b+c)/4)<ecap
                assert float(r['tail'])+float(r['spread'])+.18<rmax
                ub=max(ub,float(r['upper_18']))
        print(f"{mode:12}  elementary upper < {quick+1.e-9:.9f}; listed dual upper < {ub+1.e-9:.9f}")
    return True
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without Python optimization flags.')
    print('Verified SHA-256 entries:',digest())
    assert evidence()
    print('PASS: threshold and ledger audit. To replay arcs and phase tables run the numerical scripts.')
