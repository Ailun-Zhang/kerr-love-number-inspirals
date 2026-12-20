"""Independent check of first-order differential-phase transfer from the compressed lag banks.
Additional costs for compression are included by the triangle inequality.
"""
from replay import *
from scipy.interpolate import make_interp_spline
from scipy.sparse import csr_matrix
def run(job):
    alt='reference' if job=='dense' else 'dense'
    A=Joint(job);B=Joint(alt)
    rowsA=A.cfg['polynomial_data'];rowsB=B.cfg['polynomial_data']
    l=A.lines
    ok=l['mask'][:,0]
    assert np.all(ok[:,None]==l['mask']) and np.array_equal(l['J'],B.lines['J'])
    assert np.array_equal(ok,B.lines['mask'][:,0])
    Ta=l['T_ref'][ok];Tb=l['T_alt'][ok]
    assert np.max(abs(Ta[[0,-1]]-Tb[[0,-1]]))<2.e-9
    Ta[[0,-1]]=Tb[[0,-1]]
    M=[np.eye(len(Ta)),make_interp_spline(Tb,np.eye(len(Tb)),k=1)(Ta),
       make_interp_spline(Tb,np.eye(len(Tb)),k=5)(Ta)]
    a=np.sqrt(l['w_ref'][ok]);b=np.sqrt(l['w_alt'][ok])
    c16=abs(lagrange()).sum(0).max()
    source=B.cfg['phase_source']
    raw=source['tail']+source['alpha_tail']+sum(row['error']+(0 if row['keep'] else row['upper'])for row in source['rows'])
    AA=l['R'][ok];BB=B.lines['R'][ok]
    # Schur bound for the compression and source remainder maps.
    schur=np.empty((len(Ta),len(Ta)))
    for i in range(0,len(Ta),20):
        sl=slice(i,i+20)
        schur[sl]=np.linalg.svd(a[sl,None,:,None]*BB,compute_uv=False)[:,:,0]
    amp=np.zeros_like(schur)
    for j in range(8):amp=np.maximum(amp,a[:,j,None]/b[None,:,j])
    op=lambda T:np.sqrt(T.sum(0).max()*T.sum(1).max())
    norm=np.array([op(schur*abs(m)) for m in M])
    extra=np.array([op(amp*abs(m)) for m in M])
    clock=max(50*np.linalg.norm(a*((m@l['omega_alt'][ok]-l['omega_ref'][ok])@l['J'].T)) for m in M)
    observed=np.zeros(3);sparse=[csr_matrix(m) for m in M]
    with np.load(DATA/f'polys_{job}.npz') as f, np.load(DATA/f'polys_{alt}.npz') as g:
        for v,u in zip(rowsA,rowsB):
            assert v['key']==u['key']
            xx=AA@decode(f,v).reshape(501,3,-1)[ok]
            yy=BB@decode(g,u).reshape(501,3,-1)[ok]
            for k,m in enumerate(sparse):
                dy=(m@yy.reshape(len(Tb),-1)).reshape(xx.shape)-xx
                observed[k]+=np.linalg.norm(a[:,:,None]*dy,axis=(0,1)).max()*c16
    bounds=norm*raw+observed+.003+A.cfg['compression_bound']+extra*B.cfg['compression_bound']
    assert max(bounds)<.187 and clock<.00021
    print(job,'reference vs opposite grid using paired, linear and quintic reads',bounds,'clock',clock)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Leave Python assertions enabled.')
    for j in ('reference','dense'):run(j)
