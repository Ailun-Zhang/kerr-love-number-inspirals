"""Standalone verification of the two fixed late-window tables, no phase refitting.
Requires Python, NumPy and SciPy. No network, archive checkout or path argument."""
from pathlib import Path
import os,sys,json,hashlib,csv,math
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.special import roots_legendre,ndtr,ndtri
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent
CUTS=json.loads((ROOT/'inputs.json').read_text(encoding='utf-8'))['cuts']
def inspect_hashes():
    for row in (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        h,name=row.split('  ',1)
        p=ROOT/name
        assert p.resolve().parent==ROOT and hashlib.sha256(p.read_bytes()).hexdigest()==h,name
def section(m):
    # Axes before flattening: quadrature node, action, lambda, time cut, ray pair member.
    source=m['source'].reshape(-1,3,20)
    r=np.einsum('ij,ijk->ik',m['speed_map'],source)
    assert abs(r).max()<.002587
    n=int(m['n']);quad=int(m['quad']);q=float(m['q'])
    knot=m['group_nodes'];u=m['u'];freq=m['angular']
    # Compare the linear and resummed forcing in the same signed orbit propagator.
    C=np.concatenate([source,source/(1.+r[:,None,:])],axis=2)
    d=m['propagation']@C
    _,w=roots_legendre(quad)
    cell=(knot[1]-knot[0])*.5*np.einsum('ijkl,j->ikl',d.reshape(n,quad,6,-1),w)
    summed=np.vstack([np.zeros_like(cell[:1]),cell.cumsum(axis=0)])
    z=m['basis']@summed[:,:2]
    z[:,2:]+=summed[:,2:]
    f=make_interp_spline(knot,z,k=5)
    knots=m['t_knots']
    tm=make_interp_spline(knots,np.log(-m['t_slope'])-4*knots,k=5)
    fm=make_interp_spline(knots,m['t_freq']*np.exp(1.5*knots[:,None]),k=5)
    def fr(x):return fm(x)*np.exp(-1.5*x[...,None])
    def T(x):return -np.exp(tm(x)+4*x)
    assert np.max(abs(fr(u)-freq))<1.e-10
    xa,wa=roots_legendre(14)
    y=f(u)
    first=(y[:,3:]-freq[:,:,None]*y[:,2:3])/q
    def aligned(s,h):
        return np.stack([s(u+h[:,i])[:,:,i] for i in range(h.shape[1])],axis=-1)
    h=-y[:,2]/T(u)[:,None]
    for iteration in range(5):
        v=u[:,None,None]+h[:,:,None]*.5*(1.+xa)
        field=aligned(f,h)
        dt=.5*h*(T(v)@wa)
        residual=dt+field[:,2]
        if iteration<4:h-=residual/(T(u[:,None]+h)+aligned(f.derivative(),h)[:,2])
    assert np.max(abs(residual))<1.e-12 and np.max(abs(h))<.001
    centered=fr(v)-freq[:,None,None,:]
    dphi=.5*h[:,None,:]*np.einsum('abc,abck,c->akb',T(v),centered,wa)
    result=(field[:,3:]-freq[:,:,None]*field[:,2:3]+dphi)/q
    def shape(Y):return Y.reshape(len(u),3,2,2,5,2).transpose(2,3,4,5,0,1)
    assert np.max(abs(shape(result)[1]-m['timing']))<1.e-9
    return shape(first)[0],shape(result)[1]
def illumination(m):
    # The duty factor is integrated exactly on all cells touched by any cut.
    edges=np.r_[.5*(m['before']+m['days'][0]),.5*(m['days'][:-1]+m['days'][1:]),0.]
    assert edges[0]>30 and np.all(np.diff(edges)<0)
    phi=(-edges*2*np.pi/365.25+m['view'][3]+np.deg2rad(20.-120.4)+np.pi/4)/np.pi
    integ=np.floor(phi)*.5+np.minimum(.5,phi%1.)
    tq=np.diff(integ)/np.diff(phi)
    assert abs(tq-1).max()<1.e-8
    return edges
def static(c,g):
    p=-.5;kap=.1875
    z=np.exp(-1j*(1.6+2*np.log(.6)))*np.prod([(p+1j*k*kap)/(p-1j*k*kap) for k in (1,2)])
    z*=g[0]*np.exp(1j*p*(c-.5))+g[1]*np.exp(1j*p*(c+.5))
    return (1.-abs(z)**2)/abs(1+z)**2
def direct(m,k,idx,lam):
    # Return magnitudes add only between orders. Within one order retain coherent interference.
    days,c,h1,h2=CUTS[k]
    j=m['Jd'].astype(float)
    p=m['angular'][idx]@j.T-.25*j[:,2]
    slope=m['derivative'][idx]@j.T
    R=float(m['rmax'])
    if lam==0:
        result=[]
        for u in [h1,h2]:
            a=abs(u[0]+u[1]*np.exp(1j*p))
            result.append(a/(1-R*a))
        return np.stack(result)
    # Strip the common unit phase exp(i*p*n*(c-.5)-i*dotw*n²*(c-.5)²/2).
    delta=np.exp(-1j*slope)
    vals=np.zeros((2,*p.shape))
    for n in range(1,16):
        coeff=np.array([[math.comb(n,j)*v[0]**(n-j)*v[1]**j for j in range(n+1)] for v in [h1,h2]])
        angle=np.exp(1j*(p-slope*(n*(c-.5)+.5)))
        cur=np.ones_like(angle)
        v0=np.zeros_like(cur);v1=np.zeros_like(cur)
        for l in range(n+1):
            v0+=cur*coeff[0,l];v1+=cur*coeff[1,l]
            cur*=angle;angle*=delta
        vals[0]+=R**(n-1)*abs(v0);vals[1]+=R**(n-1)*abs(v1)
    return vals+.10*(.10*R)**15/(1.-.10*R)+1.e-11
def limit(s,e,d):
    alpha=ndtr(ndtri(.05)+d)
    z=brentq(lambda u:ndtr(u-s)-ndtr(-u-s)-alpha,0.,s+d+12.)
    return ndtr(ndtri(2*ndtr(z)-1)+e)
def dual(G,delta,N=65536):
    xx,xy,yy=G[0,0],G[0,1],G[1,1]
    a=np.sqrt((xx-2*xy+yy)/4)
    c=(xx-yy)/(4*a)
    b=np.sqrt(max(0.,(xx+2*xy+yy)/4-c*c))
    assert a>abs(c)>0 and b>0
    alpha=ndtr(ndtri(.05)+delta)
    # Match the two exponential tilts at the endpoints of the normal likelihood interval.
    v=brentq(lambda t:ndtr(t-a)-ndtr(-t-a)-alpha,0.,a+8,xtol=2.e-14)
    u1,u2=c+a,c-a
    common=np.exp((a*a-c*c)/2)/np.sinh(2*a*v)
    m1=common*np.sinh((a-c)*v)
    m2=common*np.sinh((a+c)*v)
    # The likelihood factor is convex. The hinge integral decreases with that factor,
    # so the exact cell minimum gives an upper Riemann sum after integrating the second Gaussian.
    grid=np.linspace(-10.,10.,N+1)
    minimum=(np.log((-u2*m2)/(u1*m1))+(u1**2-u2**2)/2)/(u1-u2)
    x=np.clip(minimum,grid[:-1],grid[1:])
    d=m1*np.exp(u1*x-.5*u1**2)+m2*np.exp(u2*x-.5*u2**2)
    q=b/2-np.log(d)/b
    tail=2*ndtr(-10.)+2.1e-9
    return alpha*(m1+m2)+np.diff(ndtr(grid))@np.maximum(0.,ndtr(q)-d*ndtr(q-b))+tail
def audit(job):
    with np.load(ROOT/(job+'.npz'),allow_pickle=False)as z:m=dict(z)
    first,new=section(m);edges=illumination(m)
    J=m['J'].astype(float)
    recorded={}
    for label in ('clipped','comparison'):
        with (ROOT/(label+'.csv')).open(encoding='utf8') as file:
            recorded[label]={(int(z['days']),int(z['lam']),z['experiment']):z for z in csv.DictReader(file) if z['job']==job}
    count=0;err=0.
    for k,(days,c,h1,h2) in enumerate(CUTS):
        clipped=np.clip((days-edges[1:])/(-np.diff(edges)),0.,1.)
        assert abs(clipped@(-np.diff(edges))-days)<1.e-10
        nominal=(m['days']<=days).astype(float)
        active=(clipped+nominal)>0
        for l in (0,1):
            direct_amp=direct(m,k,active,l)
            for label,exposure in [('clipped',clipped),('comparison',nominal)]:
                fac=exposure[active]
                W=fac[:,None]*m['weight'][active]
                rho=np.sqrt(W.sum())
                cal=m['envelope'][active]*fac[:,None]
                maxR=float(m['rmax'])
                direct_bound=np.sqrt((direct_amp**2*cal[None,:,:]).sum(axis=(1,2))).max()
                cap=np.sqrt(cal.sum())*.1/(1.-.1*maxR)
                tail=np.linalg.norm(np.sqrt(W)*(m['phase_tail'][active]@abs(J.T)))
                assert direct_bound<=cap and tail<1.e-6
                vectors=[];old=[]
                for a,g in enumerate((h1,h2)):
                    assert abs(g[0])+abs(g[1])<=.1 and abs(g[2])<=50 and 150<=c<=250
                    assert abs(static(c,g)-1.)>.05009
                    shift=np.array(g[3:])+m['angular'][active]*g[2]
                    for out,H in [(vectors,new),(old,first)]:
                        phase=(H[l,k,a,active]+shift)@J.T
                        out.append(np.sqrt(W)*np.expm1(1j*phase))
                for name,scale in [('nominal',1.),('fixed_full_rho',m['full_snr']/rho)]:
                    odd=scale*.5*np.linalg.norm(vectors[0]-vectors[1])
                    even=scale*.5*np.linalg.norm(vectors[0]+vectors[1])
                    a=limit(odd,even,scale*(tail+direct_bound+.0001))
                    b=limit(odd,even,scale*(tail+cap+.0001))
                    G=scale**2*np.array([[np.vdot(x,y).real for y in vectors] for x in vectors])
                    a2=min(a,dual(G,scale*(tail+direct_bound+.0001))) if odd<6. else a
                    b2=min(b,dual(G,scale*(tail+cap+.0001))) if odd<6. else b
                    row=recorded[label][days,l,name]
                    values=dict(odd=odd,even=even,ray_strip=a,cap_strip=b,rho=rho*scale,
                       assigned_days=exposure@(-np.diff(edges)),tail=tail*scale,
                       odd_first=scale*.5*np.linalg.norm(old[0]-old[1]),C1=static(c,h1),C2=static(c,h2),
                       direct=scale*direct_bound,direct_cap=scale*cap,ray_upper=a2,cap_upper=b2,
                       signal_plus=scale*np.linalg.norm(vectors[0]),signal_minus=scale*np.linalg.norm(vectors[1]),
                       even_first=scale*.5*np.linalg.norm(old[0]+old[1]),scale=scale,
                       radius=scale*(tail+direct_bound+.0001),radius_cap=scale*(tail+cap+.0001),
                       phase_shift=scale*max(np.linalg.norm(vectors[j]-old[j]) for j in (0,1)),
                       n=int((fac>0).sum()),active_n=int((W.sum(axis=1)>0).sum()))
                    err=max(err,max(abs(v-float(row[tag]))for tag,v in values.items()))
                    count+=1
                    if label=='clipped' and l==1:
                        print(f"{job} {days:2d}d {name:16} rho={float(rho*scale):10.6f} strip={a:.8f} cap={b:.8f}")
    assert count==40 and err<1.e-8,err
    print(job,'max table error',format(err,'.3g'))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions must be enabled.')
    if (ROOT/'SHA256SUMS').exists():inspect_hashes()
    for j in ('reference','dense'):audit(j)
    print('PASS: 80 table rows, both grids, both flight laws, both exposure conventions.')
