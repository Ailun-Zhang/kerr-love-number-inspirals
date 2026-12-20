"""A deliberately misspecified response shape. The reader uses only the 200 M calibration."""
from meter import *
def run(job,model='ideal',view='rms',simulate=True):
    r=Receiver(job=job,view=view,model=model)
    z=dict(np.load(here/f'challenge_{job}.npz'))
    q=z['coef'];t=z['delays']
    assert (abs(q).sum(axis=1)<.10).all()
    p=-.5;k=3/16
    Z=(q@np.exp(1j*p*t))*np.exp(-1j*(1.6+2*np.log(.6)))*np.sinc(.5/(2*np.pi))**6*np.prod([(p+1j*j*k)/(p-1j*j*k)for j in (1,2)])
    assert max(abs(Z-r.z))<2.e-14
    assert max(abs(Z-z['zeta']))<2.e-14
    assert np.allclose(t,np.arange(154,285,2))
    assert not np.any(q[0,47:]) and not np.any(q[1,:19])
    M=np.column_stack((z['J'][r.in_band.nonzero()[1]],r.F))
    rows=[]
    rng=np.random.default_rng(1871+(job=='dense'))
    for field in ('response','corrected'):
        for lam in (0,1):
            for side,sgn in enumerate((1,-1)):
                for iy,c in enumerate([200,238]):
                    phase=z[field][lam,side,iy][r.in_band]
                    # An explicit attainable offset with only three linked angles and one clock.
                    local=np.linalg.lstsq(M*r.a[:,None],r.a*phase,rcond=1.e-12)[0]
                    assert abs(local[3])<50
                    delta=phase-M@local
                    distance=np.linalg.norm(r.a*np.expm1(1j*delta))
                    budget=distance+.017+.001 if lam==0 else distance+.017+.196
                    if c==238 and view=='rms':
                        assert distance<.749 and budget<1.
                        if lam==1:assert z['operator']*z['remainder']+.0001<.196
                    # For illustrations use the originally received waveform, not the attainable offset.
                    u=r.a*np.exp(1j*phase)
                    est,val,ci=r.read(u)
                    truth=static(sgn,Z[iy])
                    row=dict(job=job,model=model,field=field,lam=lam,sgn=sgn,c=c,truth=truth,tv=z['TV'][iy],
                             attainable=distance,dr=local[0],dtheta=local[1],dphi=local[2],clock=local[3],
                             amp=float(est),reading=float(val),lo=ci[0],hi=ci[1])
                    if simulate and field=='corrected'and lam==1:
                        pts=4096;hit=[];precision=[];sigma=[]
                        for start in range(0,pts,128):
                            noise=rng.standard_normal((128,2,len(u)))
                            value,read,interval=r.read(u+noise[:,0]+1j*noise[:,1])
                            hit.extend((interval[:,0]<=truth)&(interval[:,1]>=truth))
                            precision.extend((interval[:,0]>=.95)&(interval[:,1]<=1.05))
                            sigma.extend(read)
                        row.update(draws=pts,empirical_coverage=np.mean(hit),empirical_agreement=np.mean(precision),dispersion=np.std(sigma),mean_C=np.mean(sigma))
                    else:row.update(draws=0,empirical_coverage='',empirical_agreement='',dispersion='',mean_C='')
                    rows.append(row)
    print(job,model,'matched and changed shape',[(x['c'],x['sgn'],round(x['reading'],6),x['empirical_coverage'],x['empirical_agreement'])for x in rows if x['draws']])
    return rows
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    validation=[]
    for job in ('reference','dense'):
        for m in ('ideal','excise'):validation.extend(run(job,m))
    table(here/'shape_comparison.csv',validation)
