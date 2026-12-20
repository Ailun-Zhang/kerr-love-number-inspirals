"""Verify the full strength-by-sweep convex-hull inequality from reduced arrays."""
from sampler import *
import hashlib,csv
from math import comb
def coefficients(n,signed):
    # Exact integer numerators of the degree elevation, divided once at the end.
    K=np.zeros((n+1,n+1))
    for i in range(n+1):
        for k in range(n+1):
            if signed:
                K[i,k]=sum((-1)**(k-j)*comb(i,j)*comb(n-i,k-j) for j in range(k+1))/comb(n,k)
            else:
                K[i,k]=comb(i,k)/comb(n,k)
    for p in (0.,.017,.2,.4991,.83,1.):
        w=np.asarray([comb(n,i)*p**i*(1-p)**(n-i)for i in range(n+1)])
        x=2*p-1 if signed else p
        assert np.max(abs(w@K-x**np.arange(n+1)))<1.e-13
    return K
def direct(q,view):
    p=q['F']-.25*q['J'][:,2];t=q['drives'];v=q['taps']
    assert abs(sum(abs(v))-.09899971)<1.e-12
    assert t[0]==154 and t[-1]==246 and np.max(abs(np.diff(t)-2))<1.e-14
    R=float(q['rmax']);V=sum(abs(v))
    B=lambda z:z/(1.-R*z)
    fourier=abs(np.polynomial.polynomial.polyval(np.exp(2j*p),v))*np.sinc(p/(2*np.pi))**6
    cap=np.minimum(B(V),B(fourier)+abs(q['rate'])*(200.*49.+.5*49.**2)*V*(1.+R*V)/(1.-R*V)**3)
    pr=q['pr_'+view];dr=q['dr_'+view]
    assert np.all(pr[q[view]>0.]>0.)
    y=np.divide(q[view],pr,out=np.zeros_like(pr),where=pr>0.)*dr
    return np.sqrt(np.sum(y*cap**2)),np.sqrt(np.sum(y))*B(.10)
def certify(job,view,model,amin):
    m=Family(job,view,model,amin)
    q=m.data
    assert np.max(abs(m.static([1.,-1.])-q['C_signs']))<1.e-13
    assert np.max(abs(.5*(q['midpoint'][0]-q['midpoint'][1])@m.J.T-q['template']))<1.e-13
    # After gamma division the compressed polynomial has degree (7,7).
    pol=q['pol']; K=coefficients(7,True); L=coefficients(7,False)
    ctrl=K@pol@L.T
    phase=np.einsum('icjk,hc->ihjk',ctrl,m.J,optimize=True)
    delta=phase[m.mask]-m.template[:,None,None]
    line=m.lines
    def centered(y):
        r=y.copy()
        for h in range(1,8):
            ix=line==h
            if np.any(ix):r[ix]-=np.average(r[ix],weights=m.a[ix]**2,axis=0)
        return r
    mag=np.linalg.norm((centered(delta)*m.a[:,None,None]).reshape(m.n,-1),axis=0).reshape(8,8)
    i,j=np.unravel_index(np.argmax(mag),mag.shape)
    def err(key):return np.linalg.norm(m.a*(q[key]@abs(m.J.T))[m.mask])
    E=err('trunc');sr=err('section');fr=err('prop');reference=err('ref_radius')
    assert E<4.1e-10
    poly=mag.max()+E+sr+fr
    true=poly+reference
    smooth,broad=direct(q,view)
    # Independent QR contrast, orthogonal to constants, F, D and five intrinsic columns.
    indicator=np.column_stack([line==h for h in range(1,8)])
    X=np.column_stack([indicator,q['F'][m.mask],q['D'][m.mask],q['X'][m.mask]])
    H=m.a[:,None]*X
    U,r=np.linalg.qr(H/np.linalg.norm(H,axis=0),mode='reduced')
    assert min(abs(r.diagonal()))>1.e-10
    contrast=m.a*m.template
    contrast-=U@(U.T@contrast)
    sep=np.linalg.norm(contrast)
    contrast/=sep
    assert np.linalg.norm(contrast@H)<1.e-7
    signed=np.einsum('i,ijk->jk',contrast*m.a,delta)
    penalty=((q['prop']+q['section']+q['trunc'])@abs(m.J.T))[m.mask]
    score_limit=abs(signed).max()+(abs(contrast)*m.a)@penalty
    # Check the registered receiver phase on 13 interior, endpoint and zero pairs.
    diff=0.;worst=0.
    for g,l in q['pairs']:
        reg,_=m.phase(g,l,registered=True)
        val,allow=m.phase(g,l)
        assert max(abs(reg-val)-allow)<2.e-10
        diff=max(diff,max(abs(reg-val)))
        if g:
            res=np.linalg.norm(m.a*centered(reg/g-m.template))
            assert res<poly+1.e-9
            assert abs((contrast*m.a)@(reg/g-m.template))<score_limit+1.e-9
            worst=max(worst,res)
        else:assert np.max(abs(reg))==0.
    rec=dict(job=job,view=view,mode=model,amin=amin,n=m.n,control=mag.max(),i=i,j=j,
        compression=E,prop=fr,section=sr,midpoint=reference,phase_poly=poly,phase_exact=true,
        d49=smooth,dTV=broad,total_smooth=true+smooth+.001,total_broad=true+broad+.001,reg_max=diff,reg_center=worst,
        projected_d=sep,projected_phase_error=score_limit)
    assert rec['total_broad']<(.148 if view=='rms'else .171)
    assert rec['total_smooth']<(.132 if view=='rms'else .156)
    return rec
def main(save=False):
    if not save:
        for line in (here/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
            digest,name=line.split('  ')
            assert hashlib.sha256((here/name).read_bytes()).hexdigest()==digest,name
    rec=[]
    for job in ('reference','dense'):
        for view in ('rms','fixed'):
            for mode in ('ideal','seven','excise'):
                for amin in (0.,12.):
                    r=certify(job,view,mode,amin)
                    if mode!='seven':
                        print(job,view,mode,'amin',amin,'n',r['n'],'orbital %.8g, smooth %.8g, total %.8g'%(r['phase_exact'],r['total_smooth'],r['total_broad']))
                    rec.append(r)
    table=here/'bounds.csv'
    if save:
        with table.open('w',encoding='utf8',newline='')as f:
            wr=csv.DictWriter(f,list(rec[0]));wr.writeheader();wr.writerows(rec)
    old=list(csv.DictReader(table.open(encoding='utf8')))
    assert len(old)==len(rec)
    for actual,expected in zip(rec,old):
        for key,v in actual.items():
            if isinstance(v,str):assert expected[key]==v
            else:assert np.isclose(float(expected[key]),v,rtol=2.e-8,atol=1.e-12),(key,expected[key],v)
    print('Verified',len(rec),'bounds with 13 registration spot checks each.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    main()
