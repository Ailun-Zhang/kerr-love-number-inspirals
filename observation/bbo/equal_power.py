"""Independent check of two matched-power experiments using only the frozen arrays.
Run python -B equal_power.py from this directory.
First regime reproduces the thresholded design. Second matches the complete
positive-weight eleven-line records, reserving the cut for the statistic only.
"""
from pathlib import Path
import os, math, json
for env in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[env]="1"
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import ndtr, ndtri
from scipy.optimize import bisect
from numpy.linalg import norm

ROOT=Path(__file__).resolve().parent
AB=((.02,.96),(-.02,-.90))
# Coordinates fixed a priori for this check: radial, polar, azimuth, clock,
# then the phase tangents for e, cos(i), spin, log M, log q in ppm.
FREQ=np.array([[.00536308,0,.01303711,-.11202079,-.00258626,-.31323236,0.,-.29220503,.34004831],
               [-.00488284,0,-.01185036,.10183705,.00246744,.28660317,0.,.26844427,-.31115980]])
LATE=np.array([[-.00385248,0,-.00994039,.08657145,-.01588109,.18160462,0.,.12773789,-.05399495],
               [.00344619,0,.00891831,-.07765833,.01435691,-.16099795,0.,-.11124696,.04535420]])
L05=np.array([[-.001351,-.003164,-.003684,.032650,-.014114,.043487,0.,.011137,.061476],
              [.001254,.002946,.003435,-.030400,.012815,-.039932,0.,-.009033,-.055914]])
L10=np.array([[-.001473,-.003392,-.003945,.034850,-.013241,.049980,0.,.017384,.050983],
              [.001340,.003096,.003608,-.031848,.012003,-.044386,0.,-.013549,-.047451]])

def read(root,base,tag):
    with np.load(root/(base+'_'+tag+'.npz'),allow_pickle=False)as f:
        return dict(f)

def phase(z,alpha,beta,lam):
    assert abs(alpha)+abs(beta)<=1 and 0<=lam<=1
    factor=np.array([math.comb(j,i)*alpha**i*beta**(j-i) for j in range(1,9) for i in range(j+1)])
    return np.polynomial.polynomial.polyval(lam,np.moveaxis(z['pol'],-1,0))@factor

def lift_controls(z):
    # Convert each normalized homogeneous degree j to total degree eight by
    # repeated degree elevation on the triangle. Sweep monomials start as
    # degree-k Bernstein form [0,...,0,1] and are elevated to seven.
    assert z['pol'].shape==(501,3,44,8)
    idx=[(j,i) for j in range(1,9) for i in range(j+1)]
    uv=[(x,y) for x in range(9) for y in range(9-x)]
    T=np.zeros((45,44))
    for col,(j,i) in enumerate(idx):
        prev={(i,j-i):1.}
        for d in range(j+1,9):
            prev={(x,y):((d-x-y)*prev.get((x,y),0.) + x*prev.get((x-1,y),0.)+
                         y*prev.get((x,y-1),0.))/d for x,y in uv if x+y<=d}
        T[:,col]=[prev.get(v,0.) for v in uv]
    B=np.zeros((8,8))
    for k in range(8):
        b=np.eye(k+1)[-1]
        for d in range(k+1,8):
            t=np.arange(d+1)/d
            b=(1-t)*np.r_[b,0]+t*np.r_[0,b]
        B[:,k]=b
    tr=[]; signs=[]
    for sx in (-1.,1.):
        for sy in (-1.,1.):
            tr.append(T*np.array([sx**i*sy**(j-i) for j,i in idx]))
            signs.extend((sx*x/8,sy*y/8) for x,y in uv)
    A=np.concatenate(tr)
    # Dimension ordering is control, epoch, fundamental phase.
    rp=(np.kron(A,B)@z['pol'].reshape(-1,352).T).reshape(-1,501,3)
    return rp, np.repeat(signs,8,axis=0)

def static_and_direct(z):
    # Real and imaginary tap transforms via explicit summation, no polynomial eval.
    p0=-.5; kap=3/16
    C=np.exp(-1j*(1.6+2*np.log(.6)))*np.sinc(p0/(2*np.pi))**6
    for m in (1,2):C*= (p0+1j*m*kap)/(p0-1j*m*kap)
    vals=C*(z['coeff']@np.exp(1j*p0*z['delays']))
    assert np.max(abs(vals-z['zeta']))<1.e-13 and abs(vals[1]-vals[0])<1.e-13
    assert np.max(abs(z['coeff']).sum(axis=1))<.09992
    c=lambda v:((1-v)/(1+v)).real
    targets=c(np.asarray(AB)@vals)
    assert targets[0]+.00063<.95 and targets[1]-.00063>1.05
    assert c(.89*vals[0])-.00063>.95 and c(-.89*vals[0])+.00063<1.05
    p=z['omega']@z['J'].T-z['J'][:,2]/4
    t=np.exp(1j*p[...,None]*z['delays'])@z['coeff'].T
    peak=np.max(np.abs(t),axis=-1)*np.sinc(p/(2*np.pi))**6
    R=z['R'];V=np.max(abs(z['coeff']).sum(axis=1))
    # Sum the derivative geometric majorant explicitly. The last term is
    # below 1e-45 of the first term and the remainder is added outward.
    tail=sum(j*j*(R*V)**(j-1) for j in range(1,52))+1e-14
    direct=np.sqrt(z['U_direct'])*np.minimum(V/(1-V*R),
        peak/(1-peak*R)+np.abs(z['rate'])*(238*49+49**2/2)*V*tail)
    assert np.max(abs(direct-z['direct']))<1.e-13
    return targets,direct

def load(root,tag):
    z=read(root,'joint/joint',tag); t=read(root,'overlap/carrier',tag)
    stress=read(root,'joint/stress',tag); J=t['J']
    assert np.array_equal(z['J'],np.array([(n,0,m) for m in (2,3) for n in range(8-m)]))
    ids=np.array([np.flatnonzero((J==j).all(axis=1)).item() for j in z['J']])
    assert np.allclose(z['F'],t['omega']@z['J'].T,rtol=0,atol=1e-14)
    assert np.allclose(z['D'],t['D']@z['J'].T,rtol=0,atol=1e-14)
    assert np.max(abs(z['X']-np.einsum('pjk,lj->plk',t['A'],z['J'])))<1e-13
    ms=4.925490947641267e-6; mz=t['mu']*ms/t['q']; dist=3.0856775814913673e25/299792458
    days=(t['time'][-1]-t['time'])*mz/t['q']/86400
    assert np.max(abs(days-z['days']*t['mu']/30))<1.e-9
    freq=abs(t['omega']@J.T)/(2*np.pi*mz)
    live=(freq>=.05)&(freq<=10)
    power=PchipInterpolator(t['knots'],t['power'])(t['u']).clip(min=0)
    w=(t['mu']*ms/dist)**2*(mz/(ms*1e6))*t['dt'][:,None]*power
    w[~live]=0; f=freq[live]
    w[live]*=(8./5)/(2e-49*f**2+4.58e-49+1.26e-51/f**4)
    werr=np.max(abs(w[:,ids]-z['W'])/(1+z['W']))
    assert werr<5.e-12 and np.array_equal(w[:,ids]>=144,z['mask'])
    target,direct=static_and_direct(z)
    assert (stress['direct_sum']>=direct.sum(axis=1)-1.e-12).all()
    assert np.min(z['loss'])>=0 and np.min(z['section'])>=0 and np.min(z['trunc'])>=0
    r=z['loss']+z['section']+z['trunc']
    known=z['registered'];worst=0.
    for ii,lm in enumerate(z['sweep']):
        for jj,(a,b) in enumerate(z['pair']):
            worst=max(worst,np.max(abs(phase(z,a,b,lm)-known[ii,:,:,jj])-r))
    assert worst<1e-9
    S=(known[0,:,:,1:3]-known[0,:,:,3:5]+known[-1,:,:,1:3]-known[-1,:,:,3:5])/4
    tmpl=np.einsum('ijk,lj->ilk',S,z['J'])
    assert np.max(abs(tmpl-z['tmpl']))<2e-12
    return z,t,w,freq,ids,days,direct,r,tmpl,stress['direct_sum'],target,werr

def upper(s,e,r):
    # Most powerful central strip at the equal mixture's size.
    tail=ndtr(ndtri(.05)+r)
    v=bisect(lambda x:ndtr(x-s)+ndtr(x+s)-1-tail,0.,16.,xtol=1e-14)
    return ndtr(ndtri(math.erf(v/np.sqrt(2)))+e)

def converse(z,t,w,J,r,direct,tau,rescale=1.,all_lines=False):
    ix,jx=np.nonzero(w>0)
    a=np.sqrt(w[ix,jx])*rescale
    err=norm(a*np.sum(abs(J[jx])*r[ix],axis=1))
    direct=rescale*direct
    delta=err+direct
    y=[]
    for (alpha,beta),row in zip(AB,tau):
        assert abs(row[3])<.12 and np.abs(row[4:]).max()<.35 and row[6]==0.
        angles=phase(z,alpha,beta,1.)+row[:3]+row[3]*t['omega']+t['A']@row[4:]
        phi=np.sum(J[jx]*angles[ix],axis=1)
        y.append(a*np.expm1(1j*phi))
    yplus,yminus=y
    s=norm(yplus-yminus)/2;e=norm(yplus+yminus)/2
    dm=norm(yminus)
    # Use the nominal negative direction u. On the alternative take an
    # arbitrary shift cancelling every deterministic physical remainder k.
    # Charge norm(shift)+norm(k) conservatively, even for the orbital error.
    charge=abs(dm-.999)+2*delta
    out=dict(rows=len(a),rho=norm(a),dminus=dm,dplus=norm(yplus),half=s,mid=e,
             direct=direct,orbit=err,error=delta,no_extra=upper(s,e,delta),
             no_extra_low_gain=upper(.95*s,.95*e,.95*delta),charge=charge)
    if not all_lines:
        assert dm<1.932 and charge<1 and out['no_extra']<.379
        out['with_budget']=.05
    else:
        assert dm>1.819 and delta+.820<1
        out['with_budget']=ndtr(ndtri(.05)+dm-1.819+delta)
        out['with_budget_low_gain']=ndtr(ndtri(.05)+.95*(dm-1.819+delta))
    return out

def certify(z,t,w,J,rad,S,direct,rp,pairs):
    keep=w>=144
    ii,jj=np.nonzero(keep);a=np.sqrt(w[ii,jj]);n=len(ii)
    # Eliminate all eleven phase offsets by weighted centering first.
    X=np.column_stack((z['F'][ii,jj],z['D'][ii,jj],z['X'][ii,jj]))
    tmpl=S[ii,jj]; G=np.column_stack((X,tmpl[:,0]-tmpl[:,1],tmpl.mean(axis=1)))
    sums=np.bincount(jj,weights=a*a)
    for k in range(G.shape[1]):
        G[:,k]-=np.bincount(jj,weights=G[:,k]*a*a)[jj]/sums[jj]
    G*=a[:,None]
    design=G[:,:-1]
    U,sing,_=np.linalg.svd(design/norm(design,axis=0),full_matrices=False)
    assert sing.min()>1.e-9
    p=G[:,-1]-U@(U.T@G[:,-1]);u=p/norm(p);d=p@u
    c=u*a
    orth=np.abs(c@X)@np.array([50.,.5,10.,10.,10.,10.,10.])
    # The first measured angle in each chain is principal. Subtracting its
    # bounded nonconstant part leaves a bounded unknown constant. Check below.
    orth+=1.e4*np.sum(abs(np.bincount(jj,weights=c)))
    assert orth<1.e-5 and np.max(abs(c@tmpl-d))<1e-8
    v=np.zeros((501,3))
    np.add.at(v,ii,c[:,None]*J[jj])
    raw=np.einsum('ijk,jk->i',rp,v)-d*pairs.sum(axis=1)
    err=np.einsum('ik,ik->i',rad[ii],abs(J[jj]))
    score=max(abs(raw))+abs(c)@err
    alpha=np.arcsin(1/a); theta=np.arcsin(5.55/(.95*(a-1)))
    B=score+norm(c*alpha)+1e-5
    assert B-score<1.0001
    sd=norm(c*theta)/5.55
    peak=peak_sep=0.
    for line in np.unique(jj):
        i=np.nonzero(jj==line)[0];prev=i[:-1];nxt=i[1:]
        sky=abs(X[nxt]-X[prev])@np.array([50.,.5,10.,10.,10.,10.,10.])
        q=alpha+theta+err; other=sky+q[prev]+q[nxt]
        phi=rp[:,ii[i],:]@J[line]
        const=np.pi+max(abs(phi[:,0]))+abs(X[i[0]])@np.array([50.,.5,10.,10.,10.,10.,10.])
        assert const+alpha[i[0]]+theta[i[0]]+err[i[0]]<1.e4
        h=np.diff(phi,axis=1)
        pk=np.max(abs(h),axis=0)
        dS=tmpl[nxt]-tmpl[prev]
        sep=np.max(abs(h-pairs@dS.T),axis=0)+np.max(abs(dS),axis=1)
        peak=max(peak,np.max(other+pk));peak_sep=max(peak_sep,np.max(other+sep))
    bad=2*n*ndtr(-5.55);coverage=1-bad-2*ndtr(-1.97)
    width=(B+1.97*sd)/d
    bound=lambda bk:1-bad-2*ndtr(-(.89*d-B-bk-1.97*sd)/sd)
    out=dict(used=n,rho_used=norm(a),min_a=min(a),svmin=sing.min(),orth_guard=orth,
             nstep=n-len(np.unique(jj)),d=d,step=peak,separate=peak_sep,
             score=score,B=B,sigma=sd,halfwidth=width,bad=bad,coverage=coverage,
             success=bound(B),success_Kerr_only=bound(B-score),direct_all=norm(direct))
    assert peak_sep<2.911 and peak<np.pi and bad<.000101 and coverage>.951
    assert d>7.4547 and B<1.0503 and sd<1.075 and out['success']>.975
    assert norm(direct)<.031
    return out

def go(root,tag):
    z,t,w,f,ids,days,direct,rad,S,ds,target,werr=load(root,tag)
    out=dict(static=target.tolist(),pchip_max_relative=werr,days_before=days[170],days_after=days[171])
    J=z['J'];wv=w[:,ids];fr=f[:,ids];hi=fr>=.2
    rp,pairs=lift_controls(z)
    for label,masked in [('gated',True),('positive',False)]:
        ok=(wv>=144) if masked else (wv>0)
        x=wv*ok*(fr>=.09)
        # Fixed-point iteration over support, avoiding scalar root solving
        # across discontinuities at the amplitude threshold.
        m=ok.copy()
        for iteration in range(32):
            g=wv[m&~hi].sum()/(x.sum()-wv[m&hi].sum())-1
            y=wv/np.where(hi,1.,1.+g)
            trial=(y>=144) if masked else (y>0)
            if np.array_equal(trial,m):break
            m=trial.copy()
        else:raise ArithmeticError("Support iteration did not stabilize")
        y[~m]=0
        assert abs(x.sum()/y.sum()-1)<1e-12
        xx=x>0;yy=y>0
        assert xx.any(axis=0).all() and yy.any(axis=0).all()
        if masked:assert (xx.sum(),yy.sum())==(2135,3534)
        else:assert (xx.sum(),yy.sum())==(2983,4446)
        ratio=np.sqrt(np.divide(y,wv,out=np.zeros_like(y),where=wv>0))
        lc=certify(z,t,y,J,rad,S,direct*ratio,rp,pairs)
        uc=converse(z,t,x,J,rad,norm(direct[xx]),FREQ)
        assert uc['half']<1.999 and uc['mid']<.088 and uc['error']<.030
        late=days<=14.
        sel=ok&late[:,None];p14=wv[sel].sum()/wv[ok].sum()
        u14=converse(z,t,wv*sel,J,rad,norm(direct[sel]),LATE,1/np.sqrt(p14))
        out[label]=dict(added_relative_psd=g,matched_snr=np.sqrt(y.sum()),
             n_wide=int(yy.sum()),n_high=int(xx.sum()),intersection=int((xx&yy).sum()),
             wide=lc,high=uc,last14_same_denominator=u14,share14=p14)
    for threshold,cases,lim in [(.05,L05,(.761,.699,.209,.197)),(.10,L10,(.513,.447,.102,.099))]:
        w0=w*(f>=threshold); late=days<=14; wl=w0*late[:,None]
        share=wl.sum()/w0.sum()
        result=converse(z,t,wl,t['J'],rad,norm(ds[late]),cases,1/np.sqrt(share),True)
        result['share']=share
        for name,ceil in zip(['no_extra','no_extra_low_gain','with_budget','with_budget_low_gain'],lim):
            assert result[name]<ceil
        out['all14_f'+str(threshold)]=result
    return out

if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable Python assertions.")
    result={k:go(ROOT,k)for k in ('reference','dense')}
    expected=json.loads((ROOT/'tables'/'equal_power.json').read_text(encoding='utf8'))
    def compare(v,w,key='results'):
        if isinstance(w,dict):
            assert set(w)==set(v),key
            for field in w:compare(v[field],w[field],key+'/'+field)
        elif key.endswith('/orth_guard'):
            # Residuals from different LAPACK implementations can vary near zero.
            assert v<1.e-5 and w<1.e-5
        else:
            assert np.allclose(v,w,atol=2.e-8,rtol=3.e-8),key
    compare(result,expected)
    print(json.dumps(result,indent=2,allow_nan=False,default=float))
