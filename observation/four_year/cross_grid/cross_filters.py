"""Re-evaluate the FREE cross-grid upper ceilings from a small set of necessary
contrasts only. Requires NumPy, SciPy, intergrid_*.npz and cross_filters_*.npz.
No original score data are required. Noise dimensions are unchanged: discarded
spare *displacements* only weaken the upper ceiling for each full score.
"""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import numpy as np
from scipy.stats import ncx2
here=Path(__file__).resolve().parent
for job in ('reference','dense'):
    file=here/f'cross_filters_{job}.npz'
    with np.load(file) as z:
        F=z['F']; idx=z['idx']; names=z['rows']
    with np.load(here/f'intergrid_{job}.npz') as z:
        assert np.array_equal(z['delta'],(z['phase_alt_at_ref']-z['phase_ref'])@z['J'].T)
        raw=np.sqrt(z['w_ref'].ravel()[idx])
        W=z['w_alt_at_ref'].ravel()[idx]
        X=np.sqrt(W)*np.exp(1j*z['delta'].ravel()[idx])
        om=z['columns'][:,:,0].ravel()[idx]
    v=np.sum(abs(F)**2,axis=2)
    assert np.max(abs(v-np.round(v)))<2.e-10 and v.max()<1.0000001
    assert np.max(abs(np.sum(F*raw,axis=-1)))<1.e-6
    clocks=np.linspace(-50.,50.,1025)
    means=np.zeros(1025)
    for i in range(0,len(clocks),16):
        rotated=X[:,:,None]*np.exp(-1j*om[:,:,None]*clocks[i:i+16])
        y=F.transpose(1,0,2)@rotated
        means[i:i+16]=np.sqrt(np.sum(abs(y)**2,axis=0)).max(axis=0)
    local=abs(clocks)<=1.5625
    # Round *down*, allow a guard on the numeric minima.
    vals=np.floor((means[local]-1.e-6)*1000).astype('int64')
    outside=14.3
    assert min(means[~local])>outside+.01
    print(job,'witness rows',names,'global lower',means.min(),'minimum outside',means[~local].min())
    print('local lower in thousandths',vals.tolist())
    for gain in [1.,1.05]:
        terms=ncx2.cdf(8.27**2,16,(gain*vals*.001)**2)
        p=terms.sum()+992*ncx2.cdf(8.27**2,16,(gain*outside)**2)
        print('gain',gain,'rounded-down analytic ceiling',p)
        assert p<(.96 if gain==1. else .48)

