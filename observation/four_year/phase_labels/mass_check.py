"""Physical subfamily only: M'=M/s,q'=q/s, so the age and orbit remain fixed.
The label box represents the exact carrier under an equivalent (not log) parameter choice.
"""
import argparse,sys,math,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
def run(base,job):
    ris=2.5e-7
    sensors=json.loads((ROOT/'mass_weights.json').read_bytes())
    aperture=next(v for v in sensors if v['job']==job)
    assert aperture['r']==5.e-6 and aperture['total']<.030
    cfg=json.loads((base/'data'/f'config_{job}.json').read_bytes())
    meta=cfg['phase_source']
    v=np.load(base/'data'/f'line_{job}.npz')
    S=np.load(ROOT/f'{job}.npz')['columns']
    order=v['order'];J=v['J'];w=v['w_ref']
    phi=v['phase_ref']@J.T
    centred=phi-(w*phi).sum(axis=0)/w.sum(axis=0)
    diff=centred.ravel()[order]+S[:,2]+S[:,3]
    assert abs(diff).max()<1.e-6
    measured=np.sqrt(w.ravel()[order])
    diameter=np.linalg.norm(measured*centred.ravel()[order])*ris
    raw=sum(q['upper'] for q in meta['rows'] if q['keep'])
    bound=meta['score_factor']*raw+.187
    # The cap-one envelope contains zero and all corrections around a common center.
    bend=max(t['all'] for t in cfg['model']['tube'])
    maxreturn=bound+2*bend
    assert maxreturn<36000.
    # Shift of the receiver clock if its range is held in fixed physical seconds.
    clock=ris*50*13.35
    carrier=ris*np.linalg.norm(np.sqrt(w)*v['delta'])
    # The positive radius budget is convex in the scale radius and vanishes at zero.
    adjusted=aperture['total']*ris/aperture['r']
    Kextra=1.05*(adjusted+clock+carrier)
    extra=Kextra+1.05*ris*maxreturn
    assert extra<.011 and Kextra<.002 and 13.39215-extra>13.38 and 1.5111+Kextra<1.52
    print(job,dict(identity=max(abs(diff)),carrier_shift=diameter,max_return=maxreturn,
          scale_response=ris*maxreturn,clock=clock,source_calibration=adjusted,extra_Kerr=Kextra,extra=extra))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',type=Path,default=ROOT.parent/'short_return')
    base=p.parse_args().base
    for j in ['reference','dense']:run(base,j)
