"""Offline MASS/AGE verifier. Evaluates clock scaling, age remapping, radiative amplitude
correction and the full calibrated echo-derivative envelope from its retained input arrays."""
from compact import *
from scipy.interpolate import make_interp_spline,PchipInterpolator
from scipy.special import roots_legendre
from types import SimpleNamespace
def local_bound(f,x,h):
    # Envelope using the convex hull on all intersecting knot spans.
    return np.array([np.max(abs(f.c[max(0,np.searchsorted(f.t,m-v,side='right')-1-f.k):min(len(f.c),np.searchsorted(f.t,m+v,side='left')+1)]),axis=0)
                   for m,v in zip(x,h)])

def bounds(knots,values,u,du):
    # The positive power envelopes use linear or shape-preserving cubic interpolation.
    low=np.minimum(values(u-du),values(u+du));high=np.maximum(values(u-du),values(u+du))
    for j,z in enumerate(u):
        cross=knots[(knots>=z-du[j])&(knots<=z+du[j])]
        if len(cross):
            vals=values(cross)
            low[j]=np.minimum(low[j],vals.min(axis=0));high[j]=np.maximum(high[j],vals.max(axis=0))
    return low,high

def age(job,data,meta,h=5.e-7):
    J=meta.active.astype(float);w=meta.per_mission.sum(axis=0)
    q=float(meta.q);n=int(data.n);quad=int(data.quad)
    U=meta.u;tau=meta.time;knots=data.age_knots
    tm=make_interp_spline(knots,np.log(-data.clock_slope)-4*knots,k=5)
    freq=make_interp_spline(knots,data.fr*np.exp(1.5*knots[:,None]),k=5)
    xp=make_interp_spline(knots,data.shape_slope,k=5)
    F0=freq(U)*np.exp(-1.5*U[:,None])
    assert abs(F0-meta.omega).max()<1.e-12
    dt=-np.exp(tm(U)+4*U)
    L=max(abs(tm.derivative().c))+4
    du0=abs(h*tau/dt);du=du0*np.exp(L*2*du0)
    assert np.all(du<=2*du0) and min(U-du)>=0. and max(U+du)<knots[-1]
    fq=local_bound(freq,U,du);f1=local_bound(freq.derivative(),U,du)
    fr1=(f1+1.5*fq)*np.exp(-1.5*(U-du)[:,None])
    # Reconstruct the integration grid and the absolute source using the saved per-knot envelope.
    src=data.source_knots
    l=np.linspace(0,src[-1],n+1)
    g,gw=roots_legendre(quad);stride=l[1]
    u=(l[:-1,None]+.5*stride*(1.+g[None,:])).ravel()
    assert np.max(abs(u-data.quad_position))<2.e-13
    S=make_interp_spline(src,np.eye(len(src)),k=5)(u)
    sf=np.exp(-u[:,None]*data.sc)
    val=(abs(S)@data.remb)*sf*.1/(1.-.1*float(data.rmax))
    T=-np.exp(tm(u)+4*u);p=float(data.pf)*np.exp(u)
    psi=data.psi
    om=freq(u)*np.exp(-1.5*u[:,None])
    dv=data.map_moment
    dtau=-(T*T/p)[:,None,None]*dv[:,0:1,:]
    B=T[:,None,None]*(dv[:,1:,:]-xp(u)[:,:,None]*dv[:,0:1,:]/p[:,None,None])
    F=np.linalg.inv(psi[:,:2,:])@B
    Q=dtau*np.column_stack([np.ones(len(u)),om])[:,:,None]-psi[:,2:,:]@F
    V=np.einsum('wtj,wj->wt',abs(np.concatenate([F,Q],axis=1)),val)
    inc=np.einsum('nqi,q->ni',V.reshape(n,quad,6),gw)*stride/2
    accum=np.vstack([np.zeros((1,6)),np.cumsum(inc,axis=0)])
    base=data.nodes
    # Node increments calculated before taking absolute differences of secular terms.
    dY=np.einsum('ijk,ik->ij',abs(np.diff(base,axis=0)),accum[:-1,:2])
    dY+=np.einsum('ijk,ik->ij',abs(base[1:]),inc[:,:2])
    dY[:,2:]+=inc[:,2:]
    H=np.zeros_like(accum)
    H+=np.einsum('ijk,ik->ij',abs(base),accum[:,:2])
    H[:,2:]+=accum[:,2:]
    # Dense interpolation at the perturbed time. Derivative map on node differences.
    spl=make_interp_spline(l,np.eye(n+1),k=5)
    coeff=np.tri(n+1,n,k=-1)
    sp=make_interp_spline(l,coeff,k=5)
    slope=abs(sp.derivative()(U))@dY+du[:,None]*(local_bound(sp.derivative(2),U,du)@dY)
    absY=abs(spl(U))@H
    freq_abs=abs(F0)
    bound=(slope[:,3:]+freq_abs*slope[:,2:3]+fr1*(absY[:,2:3]+du[:,None]*slope[:,2:3]))*du[:,None]/q
    # Taylor bound on the unmodified Kerr phase at the shifted age.
    curvature=fr1*(h*abs(tau))[:,None]*du[:,None]/q
    if np.max(abs(spl.derivative()(U)@coeff-sp.derivative()(U)))>1.e-9:raise ArithmeticError('spline slope')
    def norms(Y):return np.linalg.norm((Y@abs(J.T))*np.sqrt(w))

    # First derivative of the actual response phase map, before absolute values.
    # Explicitly retain cancellation between perturbed orbital phase and time labels.
    M0=np.concatenate([F,Q],axis=1)
    M0=M0*val[:,None,:]*(stride/2)
    M0=(M0.reshape(n,quad,6,3)*gw[None,:,None,None]).transpose(0,2,1,3).reshape(n,6,-1)
    E=np.zeros((n,6,6));E[:,:,:2]=base[1:];E[:,2:,2:]=np.eye(4)
    sf0=spl(U)[:,1:];sf1=spl.derivative()(U)[:,1:]
    fprime=(freq.derivative()(U)-1.5*freq(U))*np.exp(-1.5*U[:,None])
    deriv=np.zeros((len(U),len(J)))
    for i in range(len(U)):
        # Coefficients of the six node variables in each of the three orbital phases.
        K=sf1[i,:,None,None]*(E[:,3:,:]-F0[i,None,:,None]*E[:,2:3,:])
        K-=sf0[i,:,None,None]*fprime[i,None,:,None]*E[:,2:3,:]
        kernel=np.cumsum(K[::-1],axis=0)[::-1]
        grad=(J[None,:,:]@kernel)@M0
        deriv[i]=np.sum(abs(grad),axis=(0,2))/q
    f2=local_bound(freq.derivative(2),U,du)
    freq2=(f2+3*f1+2.25*fq)*np.exp(-1.5*(U-du)[:,None])
    Y2=local_bound(sp.derivative(2),U,du)@dY
    Y0=absY+slope*du[:,None]
    curvature2=(Y2[:,3:]+(freq_abs+fr1*du[:,None])*Y2[:,2:3]+
                2*fr1*slope[:,2:3]+freq2*Y0[:,2:3])/q
    d1=np.linalg.norm(np.sqrt(w)*deriv*du[:,None])
    d2=norms(.5*curvature2*du[:,None]**2)
    drift=norms(fr1*du[:,None]*50.)

    return du,fr1,norms(curvature),d1+d2

def reception(data,meta,du,f1,a=4.5e-6,h=5.e-7):
    J=meta.active.astype(float); W=meta.per_mission
    u=meta.u;F=meta.omega
    fcent=F@J.T
    df=(f1@abs(J.T))*du[:,None]
    rate=a+h+a*h
    dfreq=(1.+rate)*df+rate*abs(fcent)
    tm0=1.e6*4.925490947641267e-6
    ff=fcent/(2*np.pi*tm0);dfHz=dfreq/(2*np.pi*tm0)
    assert min((ff-dfHz).ravel())>2.e-5 and max((ff+dfHz).ravel())<.11

    t=data.age_knots
    stokes=make_interp_spline(t,data.stokes,k=1)
    rms=make_interp_spline(t,data.power,k=1)
    P=PchipInterpolator(t,data.power);p0=P(u)
    pmin,pmax=bounds(t,P,u,du);lmin,lmax=bounds(t,rms,u,du)
    assert np.min(lmin)>0 and np.min(pmin)>0
    smin,smax=bounds(t,stokes,u,du)
    scmax=pmax/lmin;scmin=pmin/lmax
    trace=(smax[:,:,0]+smax[:,:,1])*scmax
    antenna2=0.;variation2=0.;dop2=0.;err=0.;direct=0.
    operator=2*np.sqrt(3.)*(1.5+1/np.sqrt(3.))
    norm=(1.-a)**(-2)/(1.-h)
    knots=data.source_knots
    _,umax=bounds(knots,make_interp_spline(knots,data.exterior,k=1),u,du)
    direct_inc=(4./np.pi)*umax*data.ysq[None,:]*(.1/(1.-.1*float(data.transmission_Rmax)))**2
    for i in range(3):
        G=data.light[i]
        wt,wt0=data.exposure[i]
        a2=(G*stokes(u)).sum(axis=-1)*p0/rms(u)
        lower=np.maximum(0.,np.minimum(G*smin,G*smax).sum(axis=-1))*scmin
        upper=np.maximum(0.,np.maximum(G*smin,G*smax).sum(axis=-1))*scmax
        assert np.max(lower-a2)<1.e-10 and np.max(a2-upper)<1.e-10
        err=max(err,np.max(abs(a2*wt-W[i])))
        shift=np.maximum(abs(np.sqrt(upper)-np.sqrt(a2)),abs(np.sqrt(a2)-np.sqrt(lower)))
        variation2+=np.sum(wt*shift**2)
        dx=2*np.pi*dfHz*data.arm[i]/299792458.
        antenna2+=np.sum(wt*trace*(operator*dx)**2)
        dop2+=np.sum(wt*a2*(2*np.pi*503.*dfHz)**2)
        eig=.5*(G[:,:,0]+G[:,:,1]+np.sqrt((G[:,:,0]-G[:,:,1])**2+G[:,:,2]**2+G[:,:,3]**2))
        direct+=np.sum((np.sqrt(eig)+operator*dx)**2*direct_inc*wt0)
    assert err<1.e-8
    rho=np.sqrt(W.sum())
    ampl=(norm-1.)*rho
    arm=np.sqrt(antenna2);dop=np.sqrt(dop2);st=np.sqrt(variation2)
    clock=50.*np.sqrt((dfreq**2*W.sum(axis=0)).sum())
    if h==0.:
        # A uniform frequency scaling changes the clock phase by
        # (s-1)*omega*tau. Its constant part on each harmonic is free.
        true=W.sum(axis=0)
        d=fcent-(true*fcent).sum(axis=0)/true.sum(axis=0)
        clock=50.*a*np.sqrt(np.sum(true*d**2))
    extra=ampl+norm*(arm+dop+st)+clock

    return extra,norm*np.sqrt(direct),err

def retime(job):
    with np.load(DATA/f'age_{job}.npz',allow_pickle=False)as src:data=SimpleNamespace(**dict(src))
    with np.load(DATA/f'modes_{job}.npz',allow_pickle=False)as src:meta=SimpleNamespace(**dict(src))
    du,f1,curv,echo=age(job,data,meta)
    amp,output,err=reception(data,meta,du,f1)
    amp0,output0,err0=reception(data,meta,0.*du,f1,5.e-6,0.)
    J=meta.active.astype(float)
    W=meta.per_mission.sum(axis=0)
    def center(x):
        return (np.sqrt(W)*(x-(x*W).sum(axis=0)/W.sum(axis=0))).ravel()
    C=center(meta.omega@J.T)
    B=center((meta.omega@J.T)*meta.time[:,None]/float(meta.q))
    Z=center(meta.phases@J.T)
    coeff=np.linalg.lstsq(np.stack([Z,C],axis=1),B,rcond=None)[0]
    h=.5e-6; a=4.5e-6
    projection=(1+a)*h*np.linalg.norm(B-coeff[0]*Z-coeff[1]*C)
    extra=a+abs(coeff[0])*(1+a)*h
    remap=(a*abs(C@Z)+(1+a)*h*abs(C@B))/(C@C)
    allowed=5e-6*abs(C@Z)/(C@C)
    assert extra<5.e-6 and remap<allowed
    assert max(err,err0)<1.e-8 and max(output,output0)<.18
    assert amp0*4/3<.05 and amp<.043 and curv<1.09e-5 and projection<.952
    assert echo*(1+a)<2.739
    cost=projection+amp+curv*(1+a)
    assert cost<1.01 and cost+echo*(1+a)<3.75
    print(job,'mass-only reception',round(amp0,8),'age curvature',format(curv,'.6g'),
          'projected age',round(projection,8),'echo',round(echo,8),'retimed reception',round(amp,8),
          'direct',round(output,8))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    for case in ('reference','dense'):retime(case)
    print('PASS: on both grids the mass and age shifts fit their stated budgets.')
