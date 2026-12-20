"""Recompute the full outgoing-wave norm bound from the retained source intensity."""
from compact import *
from scipy.interpolate import make_interp_spline
def aperture(freq,frame,vertices,length):
    x=2*np.pi*length/299792458.*freq
    k,p,q=np.moveaxis(frame,1,0)
    delay=np.exp(-1j*x); terms=[]
    for v,r in zip(vertices,np.roll(vertices,-1,axis=0)):
        sh=r-v
        ip,iq=p@sh,q@sh
        vec=np.column_stack((ip*ip-iq*iq,2*ip*iq))
        u=(k@sh)[:,None]
        a=np.sinc((1+u)*x/(2*np.pi))
        b=np.sinc((1-u)*x/(2*np.pi))
        phase=np.exp(-.5j*(k@(r+v))[:,None]*x)
        terms.append((vec,(a+delay*b)*phase,(b+delay*a)*phase))
    def mic(i):
        a,b=terms[i],terms[i-1]
        return a[0][:,None,:]*a[1][:,:,None]-b[0][:,None,:]*b[2][:,:,None]
    l,m,n=map(mic,range(3))
    ap,ac=np.moveaxis((n-l)/np.sqrt(2.),-1,0)
    ep,ec=np.moveaxis((l-2*m+n)/np.sqrt(6.),-1,0)
    h=abs(ap)**2+abs(ep)**2
    j=abs(ac)**2+abs(ec)**2
    cross=ap.conj()*ac+ep.conj()*ec
    return .5*(h+j+np.sqrt((h-j)**2+4*abs(cross)**2))
def noise(det,f,L):
    fq=np.clip(f,2.e-5,.11)
    if det==2:
        pos=1.e-24;acc=1.e-30*(1.+1.e-4/fq)
    else:
        pos=([15.e-12,8.e-12][det])**2*(1.+(.002/fq)**4)
        acc=(3.e-15)**2*(1.+(.0004/fq)**2)*(1.+(fq/.008)**4)
    x=2*np.pi*L/299792458.*fq
    S=8./L**2*((2.+np.cos(x))*pos+2.*(3.+2.*np.cos(x)+np.cos(2.*x))*acc/(2*np.pi*fq)**4)
    S[f!=fq]=np.inf
    return S
def run(job):
    with np.load(DATA/f'direct_{job}.npz',allow_pickle=False)as src:D=dict(src)
    with np.load(DATA/f'modes_{job}.npz',allow_pickle=False)as src:M=dict(src)
    with np.load(DATA/f'age_{job}.npz',allow_pickle=False)as src:
        lengths=src['arm'];nodes=src['source_knots']
    stage=load('lag_'+job)
    Y=M['J'].astype(float)
    outer=(Y[:,:,None]*Y[:,None,:]).reshape(len(Y),9)
    for kind in ('nominal','clean'):
        H=(M[kind]@outer).reshape(len(M['u']),3,3)
        Gi=D['Gi']
        norm=np.sqrt(np.linalg.eigvalsh(Gi.transpose(0,2,1)@H@Gi).max())
        assert abs(norm-stage['transfer_'+kind])<2.e-9
    freq=abs(M['omega']@D['J'].T)/(2*np.pi*4.925490947641267)
    power=make_interp_spline(nodes,D['intensity'],k=1)(M['u'])
    envelope=(4./np.pi)*power*D['angular_bound']*(.10/(1.-.1*D['rmax']))**2
    total=0.
    for i,L in enumerate(lengths):
        for k in range(0,len(power),12):
            t=slice(k,k+12)
            lam=aperture(freq[t],D['frames'][i,t],D['vertices'],L)
            assert 0<=lam.min() and lam.max()<48.
            total+=np.sum(envelope[t]*lam*D['weight'][i,t,None]/noise(i,freq[t],L))
    result=np.sqrt(total)
    print(job,'source lines',len(D['J']),'return bound at TV=.10',format(result,'.10f'))
    assert .17<result<.18
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    for job in ('reference','dense'):run(job)
    print('PASS: direct radiation fits the 0.18 allowance on both grids.')
