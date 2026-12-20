"""Local file-integrity, inversion and receiver checks."""
from pathlib import Path
import hashlib,os,subprocess,sys
if not __debug__:raise SystemExit('Enable Python assertions')
root=Path(__file__).resolve().parent
for row in (root/'CONTENTS.sha256').read_text(encoding='utf8').splitlines():
    digest,name=row.split('  ',1)
    with (root/name).open('rb')as stream:
        assert hashlib.file_digest(stream,'sha256').hexdigest()==digest,name
print('Distributed files match the SHA-256 record.',flush=True)
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',PYTHONIOENCODING='utf8',
          MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
for task in ['stationary/invert.py','observation/verify.py']:
    subprocess.run([sys.executable,'-B',str(root/task)],cwd=root,env=env,check=True)
print('Stationary inversion and observation checks passed.')
