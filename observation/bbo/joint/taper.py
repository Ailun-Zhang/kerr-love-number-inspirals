"""Supplemental taper stress. Run locally with NumPy and default assertions."""
from replay import *
from design import fit
def tail(x):return .5*math.erfc(x/math.sqrt(2.))
def interval(r,sigma,shift):
    width=1.97*sigma+shift
    margin=.89*r['d']-width-shift
    cover=1.-r['pbad']-2.*tail(1.97)
    contained=max(0.,1.-r['pbad']-2.*tail(margin/sigma))
    exclude=max(0.,1.-r['pbad']-tail((.988*r['d']-width-shift)/sigma))
    return width/r['d'],cover,contained,exclude
def check(job):
    s=Joint(job)
    window=dict(np.load(here/f'window_{job}_0.16_1_0.005.npz'))
    pack=dict(np.load(here/f'stress_{job}.npz'))
    assert np.array_equal(window['J'],s.J) and np.array_equal(s.J,pack['J'])
    assert np.max(abs(window['W']-s.W))<2.e-8
    assert np.max(window['drift'])<1.e-9
    for k,limit,method in ((32,.05,'ordinary QR'),(14,1.,'box robust')):
        t=np.flatnonzero(window['methods']==k)[0]
        gain,local,numeric=np.moveaxis(window['record'][t],-1,0)
        W=window['W']*gain**2*(local<=limit)
        assert np.array_equal(W,pack[f'W{k}']) and np.array_equal(local,pack[f'local{k}'])
        if k==14:
            independent=fit(s.data,W,local)
            assert np.max(abs(independent-pack['contrast14']))<1.e-7
        c=pack['contrast14'] if k==14 else None
        r=s.certify(W,contrast=c,b=1.,clip=5.55,gain=.95,ppm=10.,local=local)
        assert np.max(abs(s.contrast-pack[f'contrast{k}']))<1.e-8
        assert np.array_equal(s.active,pack[f'active{k}'])
        # Global returned field in the frozen, real, per-cell response. The row sums are prior absolute amplitude envelopes.
        direct=math.sqrt(2.)*np.linalg.norm(pack['direct_sum'][s.active.any(axis=1)])
        assert direct<.241
        # Arc bias and independently evaluated global secant variance.
        m=s.active;a=np.sqrt(W[m]);L=local[m];v=s.contrast[m]
        f=lambda x:a*np.arcsin((L+x)/a)
        bias=abs(v)@f(0)+np.linalg.norm(v*(f(1)-f(0)))
        assert abs(bias-r['angular_bias'])<1.e-11
        g=lambda x:(a*np.arcsin(5.55/(.95*(a-L-x)))/5.55)**2
        var=(v*v)@g(0.)+np.linalg.norm(v*v*(g(1.)-g(0.)))
        assert var<r['sigma']**2
        # Final decisions use the simpler rowwise worst variance. The better secant is an optional cross-check.
        shift=bias+r['max_score']+1.e-6
        half,coverage,power,exclude=interval(r,r['sigma'],shift)
        _,_,tight,_=interval(r,math.sqrt(var),shift)
        assert r['lift_ok'] and coverage>.95 and power>.95
        item={key:r[key]for key in ('job','n','pairs','rho','d','pbad','sigma','angular_bias','max_score',
              'max_increment','lift_separate','peak')}
        item.update(k=k,method=method,local_limit=limit,local_max=L.max(),global_b=1.,real_direct=direct,
           direct_lines=pack['direct_count'].item(),drift=window['drift'].max(),
           zero_score_entries=int((abs(v)<1.e-11).sum()),half=half,coverage=coverage,containment=power,
           exclude_C1_end=exclude,secant_sigma=math.sqrt(var),secant_containment=tight)
        yield item
def main(save=False):
    if not save:
        for row in (here/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
            digest,name=row.split('  ',1)
            assert hashlib.sha256((here/name).read_bytes()).hexdigest()==digest,name
    rows=[]
    for job in ('reference','dense'):
        for q in check(job):
            print(job,q['method'],'n',q['n'],'d %.7f, lift %.7f, coverage %.7f, containment %.7f'%tuple(q[k]for k in ('d','lift_separate','coverage','containment')))
            rows.append(q)
    if save:table(here.parent/'tables'/'taper.csv',rows)
    old=list(csv.DictReader((here.parent/'tables'/'taper.csv').open(encoding='utf8')))
    assert len(rows)==len(old)
    for a,b in zip(rows,old):
        for key,v in a.items():
            if isinstance(v,str):assert v==b[key]
            else:assert np.isclose(v,float(b[key]),rtol=3.e-7,atol=1.e-10),(key,v,b[key])
    print('All four supplemental cases verified.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    main()
