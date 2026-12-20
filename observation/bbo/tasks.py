"""Individual numerical checks for verify.py. All checked-in tables stay read-only."""
import os,sys,math,csv,contextlib,io,json
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
from pathlib import Path
import numpy as np
from scipy.special import ndtr,ndtri
BASE=Path(__file__).resolve().parent
TABLES=BASE/'tables'
JOBS=('reference','dense')
def silence():
    return contextlib.redirect_stdout(io.StringIO())
def compare(name,rows,ignore=(),atol=2.e-9,rtol=5.e-7):
    with (TABLES/(name+'.csv')).open(encoding='utf8') as f:ref=list(csv.DictReader(f))
    assert len(ref)==len(rows),(name,len(ref),len(rows))
    for i,(expected,actual) in enumerate(zip(ref,rows),1):
        assert set(expected)==set(actual),(name,i,set(expected)^set(actual))
        for key,want in expected.items():
            if key in ignore:continue
            val=actual[key]
            if isinstance(val,(str,bool,np.bool_)):
                assert str(val)==want,(name,i,key,val,want)
            else:
                assert math.isclose(float(val),float(want),abs_tol=atol,rel_tol=rtol),(name,i,key,val,want)
    return len(rows)
def links():
    import extensions
    checked=[extensions.cross(j) for j in JOBS]
    assert max(r['nominal_upper'] for r in checked)<.179
    assert all(r['selected20']==854 and r['selected05']==3598 for r in checked)
    high=extensions.high()
    compare('calibration',checked)
    compare('high_extension',[high])
    print('Shared calibration     2 grids, 854 and 3,598 retained rows, |delta zeta| < 1e-13')
    print('High-m control         reference m=9..18 at .20 Hz, S=%.8f, E=%.8f, upper %.9f'%(high['odd'],high['even'],high['rounded_upper']))
def seven(noisy=False):
    sys.path.insert(0,str(BASE/'meter'))
    import meter,challenge
    with silence():rows=meter.audit()
    compare('risk',rows)
    nominal=[x for x in rows if x['view']=='rms' and x['model']=='ideal' and x['radius']==1.]
    assert len(nominal)==2 and all(r['n']==854 and r['peak']<math.pi and r['coverage']>.9511
        and r['kerr_success']>.9966 and r['reject_endpoints']>.9998 for r in nominal)
    with silence():tests=[r for j in JOBS for model in ('ideal','excise')for r in challenge.run(j,model,simulate=noisy)]
    ignore=() if noisy else ('draws','empirical_coverage','empirical_agreement','dispersion','mean_C')
    compare('shape_comparison',tests,ignore=ignore,atol=3.e-8)
    alias=[x for x in tests if x['model']=='ideal' and x['c']==238 and x['sgn']==1 and x['lam']==0]
    assert len(alias)==4 and max(x['attainable']for x in alias)<.749
    assert all(x['attainable']+.018<1. and x['truth']<.95 for x in alias)
    print('Seven-line .20 Hz     b=1, rows=854, coverage >= %.7f, Kerr success >= %.7f'%(
        math.floor(1.e7*min(x['coverage'] for x in nominal))/1.e7,math.floor(1.e7*min(x['kerr_success'] for x in nominal))/1.e7))
    print('Changed profile        c=238, positive sign, lambda=0, gap <= %.6f before .018 allowance'%(
        math.ceil(max(x['attainable'] for x in alias)*1e6)/1.e6))
    if noisy:
        import experiments
        sample=[r for u,j in enumerate(JOBS)for v,mode in enumerate(('ideal','excise'))for r in experiments.run(j,mode,1024,77459+20*u+v)]
        compare('injections',sample,atol=3.e-8)
        print('Seven-line injections  %d calibrated and %d profile-comparison trials'%(sum(x['draws'] for x in sample),sum(x['draws'] for x in tests)))
def upper():
    from full_alternative import check
    from sidebands import run
    with silence():
        result=[r for j in JOBS for r in check(j)]
        small=[r for j in JOBS for r in run(j)]
    compare('full_alternative',result)
    compare('sidebands',small)
    assert max(r['upper'] for r in result)<.179
    six=[r for r in small if r['max_n']==2]
    assert all(r['coords']==2143 and r['C']-.00063>1.05 and r['d']<4.63034
          and r['power_fraction']>.9614 and r['robust_low_upper']<.837 for r in six)
    assert ndtr(ndtri(.05)+.95*(4.63034-1.9+.028+.005))<.837
    assert all(r['unit_upper']<.820 for r in small if r['max_n']==1)
    print('Full .20 Hz arrays     2,051 / 2,120 ideal labels, success upper < .179')
    print('Six-line deletion      96.14% of selected power retained, robust worst-case success < .837')
def stress_rows():
    from read_joint import Mixture
    import taper
    diagnostics=[];decisions=[]
    for j in JOBS:
        pack=np.load(BASE/'joint'/f'stress_{j}.npz')
        for row in taper.check(j):
            diagnostics.append(row)
            k=row['k']
            args=(pack['W'+str(k)],pack['contrast'+str(k)],pack['local'+str(k)])
            m=Mixture(j,'K'+str(k),profile=args)
            assert np.array_equal(m.mask,pack['active'+str(k)])
            assert m.info['lift_ok'] and m.coverage>.95 and m.precise>.95
            decisions.append(m.q)
    return diagnostics,decisions
def joint(noisy=False):
    from read_joint import Mixture,Joint,simulate
    families=[];counts=[];risks=[];samples=[]
    for index,j in enumerate(JOBS):
        s=Joint(j)
        count,raw,projection=s.spot()
        assert count==52
        counts.append(count)
        for k,mode in enumerate(('ideal','epoch','pair')):
            w=None if mode=='ideal' else s.weights(1.,mode)
            for b in (1.,1.5):
                r=s.certify(W=w,b=b)
                assert r['lift_ok'] and r['max_increment']<.0011
                families.append(dict(kind=mode,**r))
                reader=Mixture(j,mode,b)
                risks.append(reader.q)
                if noisy and b==1. and mode!='pair':samples.extend(simulate(reader,seed=28324+2*index+k))
    compare('joint',families)
    compare('mixed_risks',risks)
    ideal=[x for x in risks if x['case']=='ideal'and x['radius']==1.]
    assert len(ideal)==2 and min(r['Kerr_lower'] for r in ideal)>.99943
    assert min(r['coverage']for r in ideal)>.95105
    diagnostics,decisions=stress_rows()
    compare('taper',diagnostics)
    compare('taper_reader',decisions)
    print('Mixture .05 Hz         3,598 ideal rows, %d registered checks, coverage > .95105, Kerr success > .99943'%sum(counts))
    for m in ['K32','K14']:
        a=[r for r in decisions if r['case']==m];p=min(r['Kerr_lower'] for r in a)
        print('Tapered %-14s %s rows, coverage >= %.6f, Kerr success >= %.6f'%(m,format(a[0]['n'],','),math.floor(1.e6*min(r['coverage']for r in a))/1.e6,math.floor(1.e6*p)/1.e6))
    if noisy:
        compare('mixed_samples',samples,atol=4.e-8)
        print('Mixed injections       %d deterministic-seed trials'%sum(x['draws']for x in samples))
def gate():
    from gate import run
    raw=io.StringIO()
    with contextlib.redirect_stdout(raw):xs=[v for j in JOBS for v in run(j)]
    rejected=[v for v in raw.getvalue().splitlines() if v.startswith('no lift certificate')]
    compare('sensitivity',xs)
    assert len(rejected)==8 and len(xs)==42,(rejected,len(xs))
    for j in JOBS:
        for k in (2.,3.,5.,10.):assert any(f'{j} ' in v and f'fraction {k} 'in v for v in rejected)
    print('Gate scan              42 verified cases; no lift certificate at extra PSD fractions 2, 3, 5, 10 on either grid')
def statistical():
    # Independent real-Gaussian quantile checks of every headline decision.
    import extensions
    for n,clip,d,B,sd,success in [(854,5.5,8.151,1.0012,1.0703,.9966),
        (3598,5.55,8.969,1.0605,1.0708,.99943),(2466,5.55,7.5958,1.2028,1.0732,.963),
        (3126,5.55,7.5034,1.2083,1.0732,.954)]:
        fail=n*math.erfc(clip/math.sqrt(2.))
        cov=1.-fail-math.erfc(1.97/math.sqrt(2.))
        val=1.-fail-math.erfc((.89*d-2*B-1.97*sd)/(sd*math.sqrt(2.)))
        assert cov>.95 and val>success,(cov,val,success)
    print('Gaussian audit         Independent rounded constants and analytic tail checks passed')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    {'links':links,'upper':upper,'gate':gate,'seven':seven,'seven_noisy':lambda:seven(True),
     'joint':joint,'joint_noisy':lambda:joint(True),'statistical':statistical}[sys.argv[1]]()
