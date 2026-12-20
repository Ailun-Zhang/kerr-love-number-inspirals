"""Recreate all article figures from the supplied tables."""
import os,sys,subprocess
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions.')
here=Path(__file__).resolve().parent
dest=here.parent/'build'/'figures'
dest.mkdir(exist_ok=True,parents=True)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
         MPLCONFIGDIR=str(dest.parent/'mplcache'),OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
for name in ['observables','sidebands','mission','bounds','conditioning']:
    subprocess.run([sys.executable,'-B',str(here/(name+'.py'))],cwd=here.parent,env=env,check=True)
for original in (here.parent/'figures').glob('*.pdf'):
    assert (dest/original.name).read_bytes().startswith(b'%PDF-'),original.name
    print('Rendered',original.name)
