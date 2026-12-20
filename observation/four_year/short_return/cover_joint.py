"""Independent full static geometry walk for fixed and subdivided panels.
No statistical or optimization code is imported here.
"""
import math,cmath
import numpy as np
def safe_static(b,sg,c,w,p):
    x0,x1,y0,y1=b[:4]
    z=complex(-.5,0)
    G=sg*cmath.exp(-1j*(.5*c+1.6+2*math.log(.6)))
    for k in (3/16,3/8):G*=(z+1j*k)/(z-1j*k)
    y=max(0.,y0,-y1)
    if y*math.cos(.0625/p)>math.sin(w/2)+x1*math.sin(.0625/p)+1.e-13:return True
    if x0*x0+y*y>1.+1.e-12:return True
    if x1*x1+max(y0*y0,y1*y1)<(10/41)**2-1.e-13:return True
    # Outside candidates require failure of at least one of a pair of quadratics.
    real=[.1*(G*complex(x,-u)).real for x in [x0,x1] for u in [y0,y1]]
    lower=.05-1.9*max(real)-.0195*min(1.,x1*x1+max(y0*y0,y1*y1))
    upper=.05+2.1*min(real)+.0205*(x0*x0+y*y)
    return min(lower,upper)>1.e-13
def walk(cfg,rows):
    nrow=rows.shape[1]
    assert nrow in (16,19,23) and np.all(np.isfinite(rows))
    assert len(rows)==cfg['N'] and np.all((rows[:,-2]>=1)&(rows[:,-2]<=8))
    use_m=(nrow==23)
    extra=[u for h in cfg['model']['limits'] for u in (-2*h,2*h)]
    grid=np.zeros(400*16,int)
    widths=[1.,1.,.015,.008,cfg['eta']]+([cfg['eta_moment']] if use_m else [])
    i=0;cut=0;safec=0;safem=0
    for p,t,n,_,_ in cfg['panels']:
        assert p in (1,2,4,8,16) and 32<=t//p<432
        grid[(t*16//p)-512:((t+1)*16//p)-512]+=1
        c=142.+(t+.5)*.25/p
        w=cfg['width']; a=.5*w+.0625/p
        y=math.sin(a)+1.e-12; u=math.cos(a)
        coef=2/(1+u);r=(1-u)/(1+u)+1.e-11
        before=i
        for s in [-1,1]:
            stack=[([0.,1.,-y,y,0.,(c/251)**2,*extra]+([-r,r] if use_m else []),0)]
            while stack:
                box,level=stack.pop(); assert level<=cfg['hard_limit']
                if use_m:
                    x0,x1,y0,y1=box[:4]
                    allowance=math.sin(a)*(y-max(0.,y0,-y1))/(u*u)+1.e-10
                    mlo=max(box[10],x0*(1/u-coef)-allowance)
                    mhi=min(box[11],x1*(1/u-coef)+allowance)
                if i<before+n:
                    q=rows[i]
                    dst=list(q[3:13])+ (list(q[17:19]) if use_m else [])
                    if q[0]==p and q[1]==t and q[2]==s and q[-3]==level and max(abs(v-r0) for v,r0 in zip(dst,box))<1.e-12:
                        if nrow>=19:
                            x0,x1,y0,y1=box[:4]
                            mn=max(10/41,math.hypot(x0,max(0.,y0,-y1)))
                            mx=min(1.,math.hypot(x1,max(abs(y0),abs(y1))))
                            assert q[13]<=mn*mn and q[14]>=mx*mx
                            assert mx<=[.3,.5,1.][int(q[-4])]+1.e-13
                        if use_m:
                            assert mlo<=mhi+1.e-12
                            assert q[15]<=min(s*mlo,s*mhi)+1.e-13 and q[16]>=max(s*mlo,s*mhi)-1.e-13
                        i+=1
                        continue
                if use_m and mlo>mhi+1.e-13:safem+=1;continue
                if safe_static(box,s,c,w,p):safec+=1;continue
                lengths=[v*(box[2*h+1]-box[2*h])for h,v in enumerate(widths)]
                k=2*lengths.index(max(lengths));mid=.5*(box[k]+box[k+1])
                left=box.copy();right=box.copy();left[k+1]=mid;right[k]=mid
                stack.extend([(right,level+1),(left,level+1)]);cut+=1
        assert i-before==n
    assert i==len(rows) and np.all(grid==1) and i+safec+safem==cut+len(cfg['panels'])*2
    return dict(accept=i,prune_static=safec,prune_mass=safem,branches=cut,panels=len(cfg['panels']))
