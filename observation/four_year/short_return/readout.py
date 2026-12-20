"""Executable test of a single 501 by 8 calibrated complex record.
Trial and panel order only affect cost. The early returns prove the same fixed event.
This is a reference implementation; a large number of clocks may be costly.
"""
from replay import *
from contrast import contrast
def apply(case,Y,threshold=8.18,priority_panel=None,priority_clock=None,batch=48):
    assert Y.shape==(501,8) and np.iscomplexobj(Y) and np.isfinite(Y).all()
    panels=list(range(400))
    if priority_panel is not None:
        panels.remove(priority_panel);panels.insert(0,priority_panel)
    pts=np.array([(t,k) for t in range(1025) for k in range(9)])
    trials=case.limits[None,:]*(pts/[512.,4.]-1.)
    if priority_clock is not None:
        pick=np.all(pts==priority_clock,axis=1)
        assert pick.sum()==1
        groups=[np.flatnonzero(pick),np.flatnonzero(~pick)]
    else:groups=[np.arange(len(pts))]
    # The same precomputed trial set and all directions are used for any input.
    y=Y.ravel()[case.order]*np.exp(-.5j*case.raw_delta)
    for group in groups:
        live=group
        for p in panels:
            rows=case.panel_rows(p)
            if not len(rows):continue
            A,B,L,R=case.panel(p)
            for i in range(0,len(rows),batch):
                b=rows[i:i+batch];directions=[]
                for r in b:
                    v,U=contrast(r,case.j,case.aord,A,B,R[int(r[-4])],case.W,L,case.edge)
                    assert v[0]>=12.848
                    directions.append(U.conj())
                G=np.ascontiguousarray(np.stack(directions,axis=1))
                keep=np.zeros(len(live),dtype=bool)
                for a in range(0,len(live),256):
                    pos=slice(a,min(len(live),a+256))
                    phase=case.S@trials[live[pos]].T
                    Z=(y[:,None]*np.exp(-1j*phase)).reshape(8,481,-1)
                    power=np.sum(abs(G@Z)**2,axis=0)
                    keep[pos]=np.all(power<threshold**2,axis=0)
                live=live[keep]
                if not len(live):break
            if not len(live):break
        if len(live):return dict(report=[.95,1.05],witness_trial=pts[live[0]].tolist())
    return dict(report=[9/11,11/9],rejected_trials=len(pts))
def pulse(job):
    case=Joint(job);case.restore()
    # A positive pulse of amplitude .027 at 164.75 M, sweep=0. The selected
    # panel order accelerates a rejection. A positive needs a complete witness.
    phase=np.load(DATA/f'pulse_{job}.npy')
    y=np.sqrt(case.lines['w_ref'])*np.exp(1j*phase)
    z=complex(-.5,0);zeta=.027*np.exp(-1j*(1.6+2*np.log(.6)+.5*164.75))
    for k in (3/16,3/8):zeta*=(z+1j*k)/(z-1j*k)
    C=(1-abs(zeta)**2)/abs(1+zeta)**2
    assert C>1.05
    answer=apply(case,y,priority_panel=59)
    assert answer.get('rejected_trials')==9225
    print(job,'one-path control',C,answer,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Leave Python assertions enabled.')
    for j in sys.argv[1:] or ('reference','dense'):pulse(j)
