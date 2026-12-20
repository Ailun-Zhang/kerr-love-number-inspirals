"""Read archived arrays, recompute gain dependence and two specific waveform tests.
Run from the comparison directory next to response."""
from pathlib import Path
import os, sys, json, math, itertools, contextlib, io
if not __debug__: raise SystemExit("Run without -O or -OO.")
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"): os.environ[key]="1"
D=Path(__file__).resolve().parent
data=D.parent/'response'/'data'
if not (data/'evidence.json').is_file(): raise SystemExit("Missing the sibling response/data directory.")
import numpy as np
from power import rho,lower,upper,calibrated,ndtr,ndtri,ncx2,brentq
def load(path):return json.loads(path.read_text(encoding="utf-8-sig"))
def compare(a,b,path=""):
    if isinstance(b,dict):
        assert set(a)==set(b),path
        for k in b:compare(a[k],b[k],path+"/"+k)
    elif isinstance(b,list):
        assert len(a)==len(b),path
        for i,(x,y) in enumerate(zip(a,b)):compare(x,y,path+"/"+str(i))
    elif isinstance(b,bool):assert bool(a)==b,path
    else:
        # Near-flat timing minima may shift while the optimum norm agrees.
        tol=2e-3 if path.endswith("/optimal_offset") else 1e-8
        if not math.isclose(float(a),float(b),abs_tol=tol,rel_tol=3e-8):raise ValueError((path,a,b))
def check_rates():
    evidence=load(data/'evidence.json')
    for mode,s,e,delta in [('mesh',1.034,.042,.194),('mesh_clean',1.109,.047,.195)]:
        rows=[]
        for job in ('reference','dense'):
            bins=evidence[job][mode]
            assert len(bins)==12
            for i,b in enumerate(bins):
                assert abs(float(b['lo'])-i/12)<1e-10 and abs(float(b['hi'])-(i+1)/12)<1e-10
                u,v,w=[float(b['gram'+k])for k in ('11','12','22')]
                rows.append([math.sqrt((u-2*v+w)/4),math.sqrt((u+2*v+w)/4),float(b['tail'])+float(b['spread'])+.18])
        peaks=np.max(rows,axis=0)
        assert (peaks<[s,e,delta]).all()
        print(mode,'maxima (s,e,delta)',peaks,'caps',(s,e,delta))
        print('gain     elementary     strip')
        for A in (.95,1.,1.05):
            elementary=ndtr(ndtri(ndtr(ndtri(.05)+A*delta)*math.exp((A*s)**2/2))+A*e)
            strip=float(upper(rho*A/.95,mode=='mesh_clean'))
            assert .05<strip<=elementary<.2
            print(f'{A:4.2f}    {elementary:.10f}   {strip:.10f}')
            if mode=='mesh' and A==.95:assert elementary<.125 and strip<.12436
    tab=dict(rho_half=brentq(lambda x:calibrated(x)-.95,100,550),
        rho_quarter=brentq(lambda x:lower(x,15,18260)-.95,50,500),
        rho_upper=brentq(lambda x:upper(x)-.95,220,1250), nominal=rho,
        base_success=1-92222*ncx2.sf(8.27**2,16,(1.05*.652)**2),
        base_size=1025*ncx2.cdf(8.27**2,16,(.95*12)**2),
        nominal_success=1-100000*ncx2.sf(8.18**2,16,1.),
        false_narrow=9225*ncx2.cdf(8.18**2,16,11.82**2),upper=upper(rho))
    compare(tab,load(D/'thresholds.json'))
    assert tab['false_narrow']<.049823 and tab['nominal_success']>.9851
    print('Calibrated 0.5M, false declaration and Kerr success',tab['false_narrow'],tab['nominal_success'])
    print('95% crossings, short and long',tab['rho_half'],tab['rho_upper'])
def check_returns():
    import equal_target as eq
    compare(eq.group,load(D/'equal.json'))
    assert abs(eq.C(eq.z)-.9474196528)<1e-9
    assert eq.TV<.1 and abs(abs(eq.taps(eq.b)).sum()-eq.TV)<1e-12
    print('Equal-static comparison, both grids verified')
def check_late():
    from duration import bounds
    got={job:bounds(job,True)for job in ('reference','dense')}
    compare(got,load(D/'duration_clipped.json'))
    for rows in got.values():
        assert all(row['limits'][1]<lim for row,lim in zip(rows,(.124,.25,.94)))
    print('Clipped final epochs, lambda=0. Equal-SNR upper limits, days 1,3,7',
          [max(rows[i]['limits'][1] for rows in got.values()) for i in range(3)])
if __name__=='__main__':
    check_rates()
    if '--rates-only' not in sys.argv[1:]:
        check_returns()
        check_late()
    print('PASS')

