"""Single read-only entry point for the BBO receiver checks."""
import os,sys
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMBA_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
import argparse,ast,csv,hashlib,math,platform,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def integrity():
    manifest=ROOT/'SHA256SUMS.txt'
    records=manifest.read_text(encoding='ascii').splitlines()
    assert records
    names=set()
    for row in records:
        sig,name=row.split('  ',1)
        f=ROOT/name
        assert name not in names and f.resolve().is_relative_to(ROOT) and f.is_file(),name
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sig,f'File digest differs: {name}'
        names.add(name)
        if f.suffix=='.py':ast.parse(f.read_text(encoding='utf8'),filename=name)
    print(f'File integrity         {len(names)} SHA-256 digests matched',flush=True)
def run(script,*args):
    command=[sys.executable,'-B','-u',str(ROOT/script),*args]
    subprocess.run(command,cwd=ROOT,check=True)
def quick():
    import tasks
    from read_joint import Mixture
    import numpy as np
    tasks.seven()
    tasks.upper()
    # The quick replay uses all strength/sweep hulls for the three b=1 designs.
    # A clean interpreter is used for the unrelated continuous sampler in --full.
    rows=[]
    with (ROOT/'tables'/'mixed_risks.csv').open(encoding='utf8') as f:
        ref=[r for r in csv.DictReader(f)if r['case']=='ideal' and float(r['radius'])==1.]
    with (ROOT/'tables'/'taper_reader.csv').open(encoding='utf8') as f:ref+=list(csv.DictReader(f))
    for j in tasks.JOBS:
        x=Mixture(j)
        assert x.info['lift_ok'] and x.precise>.99943 and x.coverage>.95105
        assert x.s.spot()[0]==52
        rows.append(x.q)
        with np.load(ROOT/'joint'/f'stress_{j}.npz') as pack:
            for n in (32,14):
                args=tuple(pack[k+str(n)] for k in ('W','contrast','local'))
                y=Mixture(j,'K'+str(n),profile=args)
                assert y.info['lift_ok'] and y.precise>.95 and y.coverage>.95
                assert np.array_equal(y.mask,pack['active'+str(n)])
                assert np.sqrt(2.)*np.linalg.norm(pack['direct_sum'][y.mask.any(1)])<.241
                rows.append(y.q)
    assert len(ref)==len(rows)==6
    for x in rows:
        r=next(v for v in ref if v['job']==x['job'] and v['case']==x['case'])
        for key,value in x.items():
            if isinstance(value,str):assert r[key]==value
            else:assert math.isclose(float(value),float(r[key]),abs_tol=2.e-9,rel_tol=3.e-7),key
    for name in ('ideal','K32','K14'):
        sub=[x for x in rows if x['case']==name]
        down=lambda v:math.floor(1.e6*min(x[v]for x in sub))/1.e6
        print(f".05 Hz {name:15} {sub[0]['n']:,} rows, coverage >= {down('coverage'):.6f}, Kerr success >= {down('Kerr_lower'):.6f}",flush=True)
    tasks.statistical()
def full():
    actions=[
      ('Cross-checking static, .20-Hz weights and high-m extension','tasks.py',('links',)),
      ('Checking the seven-line continuous calibration','meter/continuous/replay.py',()),
      ('Replaying calibrated and deliberately mismatched injections','tasks.py',('seven_noisy',)),
      ('Rebuilding mixed-profile scores, local stresses and noise injections','tasks.py',('joint_noisy',)),
      ('Injecting signed mixtures into the two tapered readers','window_injections.py',()),
      ('Replaying all low-edge and added-noise settings','tasks.py',('gate',)),
      ('Independently integrating selected real sine and cosine products','overlap/direct.py',()),
      ('Rebuilding the real carrier receiver and added m=9..18 contribution','overlap/check.py',('--full','--high'))]
    for k,(desc,script,args)in enumerate(actions,1):
        print(f'\n[{k}/{len(actions)}] {desc}',flush=True)
        run(script,*args)
def main():
    if not __debug__:raise RuntimeError('Enable Python assertions. Do not use -O or -OO.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='Include exposures, all local Gram checks, extra harmonics and simulated records')
    args=parser.parse_args()
    t0=time.perf_counter()
    import numpy,scipy
    print(f'BBO receiver   |   {"full" if args.full else "quick"} replay   |   Python {platform.python_version()}   NumPy {numpy.__version__}   SciPy {scipy.__version__}',flush=True)
    if args.full:
        import numba
        print('Numba',numba.__version__,flush=True)
    integrity()
    quick()
    if args.full:full()
    print(f'\nPASS   |   {"full" if args.full else "quick"} numerical replay   |   {time.perf_counter()-t0:.1f} s',flush=True)
    print('Conditional on supplied finite source and response arrays. No detector data were used.')
if __name__=='__main__':main()
