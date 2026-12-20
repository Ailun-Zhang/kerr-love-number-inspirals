"""Late observations only. Check two explicit alternatives for each nested time cut.
No search is needed. Use check.py in this kit.
The reference experiment uses all retained harmonics, fixed observation epochs, and lambda=0.
"""
import os,sys,math,json
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.special import ndtr,ndtri
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq
path=Path(__file__).resolve().parent
root=path.parent/'response'
sys.path.insert(0,str(root))
from direct import aperture,noise
data=root/'data'
# Last column entries are (left, right, phase clock, radial, polar, azimuthal angle).
cuts=[
(1,160.78170,(-.05096005,.04415252,-.58450,.0271141,.0569304,.0673105),(.05357813,-.04642087,.65926,-.0305823,-.0641966,-.0758991)),
(3,211.25079,(-.05130507,.04387664,2.75771,-.1280013,-.2662904,-.3144096),(.05390170,-.04609730,-2.91750,.1354173,.2817299,.3326418)),
(7,229.87866,(.05096418,-.04414918,-.94943,.0443711,.0920607,.1085965),(-.05358204,.04641696,1.03135,-.0481806,-.1000049,-.1179770)),
(14,230.99097,(.04415262,-.05095991,-.08688,.0054350,.0057888,.0056002),(-.04642099,.05357801,.09569,-.0058981,-.0065044,-.0063863)),
(30,249.83449,(-.04415186,.05096086,-1.33280,.0619743,.1307103,.1552947),(.0464201,-.0535789,1.38614,-.0644479,-.1359552,-.1615359))]
def static(c,w):
    p=-.5;k=3/16
    r=w[0]*np.exp(1j*p*(c-.5))+w[1]*np.exp(1j*p*(c+.5))
    z=np.exp(-1j*(1.6+2*np.log(.6)))*np.prod([(p+1j*j*k)/(p-1j*j*k)for j in (1,2)])*r
    return (1-abs(z)**2)/abs(1+z)**2
def signals(job):
    meta=json.loads((data/f'lag_{job}.json').read_text(encoding='utf8'))
    raw=meta['source']
    dF=raw['tail']+sum(x['error']+(0 if x['keep'] else x['upper']) for x in raw['rows'] if x['drift_power']==0)
    resid=raw['numerical']+meta['penalty_nominal']
    assert dF*meta['transfer_nominal']+raw['numerical']<=raw['zero']+1.e-8
    h=np.zeros((len(cuts),2,501*3))
    with np.load(data/f'lag_{job}.npz',allow_pickle=False)as pack:
        for row in meta['transfer']:
            if row['a']!=0:continue
            j=row['j']; key=row['key']
            X=pack[key+'_left'].T@(row['quantum']*pack[key+'_right'])
            for i,(_,c,a,b)in enumerate(cuts):
                for l in range(j+1):
                    u=(c-.5+l/j-meta['delay_origin'])/meta['delay_step']
                    ids=int(np.floor(u))+np.arange(-7,9)
                    W=np.array([np.prod((u-ids[ids!=z])/(z-ids[ids!=z]))for z in ids])
                    assert abs(W.sum()-1)<1e-11 and min(ids)>=0 and max(ids)<X.shape[1]
                    v=math.comb(j,l)*(X[:,ids]@W)
                    for k,g in enumerate((a,b)):
                        h[i,k]+=(g[0]*10)**(j-l)*(g[1]*10)**l*v
    return h.reshape(len(cuts),2,501,3),dF,resid
def strip(s,e,r):
    alpha=ndtr(ndtri(.05)+r)
    v=brentq(lambda x:ndtr(x-s)-ndtr(-x-s)-alpha,0.,s+r+12.)
    return ndtr(ndtri(2*ndtr(v)-1)+e)
def read(job,k):
    with np.load(data/f'{k}_{job}.npz',allow_pickle=False)as pack:return dict(pack)
def bounds(job,clip=False):
    M=read(job,'modes'); D=read(job,'direct'); A=read(job,'age')
    h,cost,extra=signals(job)
    active=M['days']<=31.
    dy=M['days']
    edges=np.r_[dy[0],.5*(dy[:-1]+dy[1:]),0.]
    assert np.max(np.abs(D['weight'][2,active]-D['weight'][0,active]))<1.e-47
    points=active.nonzero()[0]
    J=M['J'].astype(float);Jd=D['J'].astype(float)
    omega=M['omega'][active]
    p=omega@Jd.T-.25*Jd[:,2]
    f=abs(omega@Jd.T)/(2*np.pi*4.925490947641267)
    power=make_interp_spline(A['source_knots'],D['intensity'],k=1)(M['u'][active])
    envelope=(4/np.pi)*power*D['angular_bound']
    assert power.min()>=-1.e-20
    response=np.zeros_like(power)
    for i,L in enumerate(A['arm']):
        for u in range(0,len(omega),16):
            r=slice(u,u+16);idx=points[r]
            response[r]+=aperture(f[r],D['frames'][i,idx],D['vertices'],L)*D['weight'][i,idx,None]/noise(i,f[r],L)
    envelope*=response
    table=[]
    for k,(ndays,c,z1,z2)in enumerate(cuts):
        frac=(np.clip((ndays-edges[1:])/(edges[:-1]-edges[1:]),0.,1.) if clip else (dy<=ndays).astype(float))
        mask=frac>0;sub=mask[active]
        assert not np.any(mask&~active)
        W=M['nominal'][mask]*frac[mask,None]
        O=M['omega'][mask]
        H=(W@(J[:,:,None]*J[:,None,:]).reshape(len(J),9)).reshape(-1,3,3)
        Gi=D['Gi'][mask]
        op=np.sqrt(np.linalg.eigvalsh(Gi.transpose(0,2,1)@H@Gi).max())
        radius=op*cost+extra
        rho=np.sqrt(W.sum())
        xm=[];direct=[];cval=[]
        for l,g in enumerate((z1,z2)):
            a,b,t,*theta=g
            assert abs(a)+abs(b)<=.1 and abs(t)<50 and 150<=c<=250
            C=static(c,g);assert abs(C-1)>.05009
            delta=(h[k,l][mask]+theta+O*t)@J.T
            xm.append(np.sqrt(W)*np.expm1(1j*delta));cval.append(C)
            # At lambda=0 the signed return factors out of each flight at the measured frequency.
            mod=abs(a+b*np.exp(1j*p[sub]))
            fac=mod/(1-D['rmax']*mod)
            direct.append(np.sqrt(np.sum(envelope[sub]*frac[mask,None]*fac**2)))
        nominal=np.sqrt(np.sum(envelope[sub]*frac[mask,None]*(.1/(1-D['rmax']*.1))**2))
        s=.5*np.linalg.norm(xm[0]-xm[1]);e=.5*np.linalg.norm(xm[0]+xm[1])
        err=radius+max(direct)+1.e-5;cap=radius+nominal+1.e-5
        amp=np.sqrt(M['nominal'].sum())/rho
        upper=[strip(a*s,a*e,a*er)for er in (err,cap)for a in (1.,amp)]
        r95=brentq(lambda a: strip(a*s,a*e,a*err)-.95,0.,max(12,6/(s+err)))
        v=dict(days=ndays,clipped=clip,n_valid=int((W.sum(axis=1)>0).sum()),rho_required=r95*rho,n_epochs=int(mask.sum()),rho=rho,center=c,C=cval,s=s,e=e,orbit=radius,direct=direct,envelope=nominal,cap=cap,scale=amp,limits=upper)
        table.append(v)
        print(job,clip,ndays,'days','rho s e d_orb d_ray p p_equal p_cap p_cap_equal',*[round(float(x),6) for x in (rho,s,e,radius,max(direct),*upper)])
    return table
