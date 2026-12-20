"""Deterministic sensitivity scan of the two-profile BBO procedure.
At the lower-frequency extension add a specified fraction of instrumental one-sided PSD,
or move the low-frequency cutoff. The nominal high-frequency band is unchanged.
"""
from read_joint import *
from scipy.integrate import quad
from scipy.optimize import brentq
def scale():
    z=brentq(lambda z:(1+z)*(299792458./70.e6)*quad(lambda t:1./np.sqrt(.3*(1+t)**3+.7),0,z)[0]-1,0.,1.)
    return (1+z)*(1.4/3.e-5)*4.925490947641267e-6
def run(job):
    base=Joint(job)
    f=abs(base.data['F'])/(2*np.pi*scale())
    assert f[base.mask].min()>=.05
    ans=[]
    cases=[(x,0.)for x in [.05,.0525,.055,.0575,.06,.065,.07,.075,.08,.09,.1,.15,.18,.20]]
    cases += [(.05,r)for r in [.1,.25,.5,.75,1.,1.25,1.5,2.,3.,5.,10.]]
    for x,r in cases:
        w=base.W*(f>=x)/(1+r*(f<.2))
        try:
            y=Mixture(job,mode='scaled',profile=(w,None,None))
        except NoLiftCertificate as e:
            print('no lift certificate',job,'edge',x,'extra PSD fraction',r,str(e))
            continue
        d=dict(job=job,f=x,extra=r,n=y.n,rho=y.q['rho'],d=y.d,sd=y.sd,bias=y.bias,score=y.info['max_score'],lift=y.info['lift_separate'],
               interval_half=y.width,coverage=y.coverage,success=max(0.,y.precise),exclude=max(0.,y.exclusion))
        ans.append(d)
        print(job,x,r,str(y.n),*[round(float(k),5)for k in [d['d'],d['sd'],d['bias'],d['success']]],flush=True)
    return ans
if __name__=='__main__':export('sensitivity',sum([run(j)for j in ('reference','dense')],[]))
