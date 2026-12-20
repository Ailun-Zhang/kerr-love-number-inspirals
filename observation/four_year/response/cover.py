"""Reconstruct every dyadic split from its leaf record; prove static exclusions directly."""
from compact import *
import cmath
def static_box(box,geom):
    x0,x1,y0,y1=box[:4]
    corners=[complex(x,y) for x in (x0,x1)for y in (y0,y1)]
    real=[(geom*z.conjugate()).real*.1 for z in corners]
    upper=.01*min(1.,max(abs(z)**2 for z in corners))
    lower=.01*(x0*x0+(0. if y0*y1<=0. else min(y0*y0,y1*y1)))
    if upper<1/1681-1.e-13 or lower>.01+1.e-13:return True
    return .05-1.90*max(real)-1.95*upper>1.e-12 and .05+2.10*min(real)+2.05*lower>1.e-12
def angle(c):
    p=-.5;k=3/16
    return cmath.exp(-1j*(1.6+2*math.log(.6)+.5*c))*(p+1j*k)*(p+2j*k)/((p-1j*k)*(p-2j*k))
def audit(case,job):
    meta=load(f'{case}_{job}')['screen'];a=unpack(case,job)
    if case=='free':
        w=.5;limits=[50.];split=[1.,1.,.015,.008];cap=36
    else:
        w=.25; limits=meta['model']['limits'];split=[1.,1.,.015,.008,.001];cap=46
    ptr=0;excluded=0;branches=0;seen=set()
    for panel in meta['panels']:
        parts,i=panel[:2]
        assert parts in (1,2)
        used=panel[4]if case=='free'else panel[2]
        for j in range(2*i//parts,2*(i+1)//parts):
            assert j not in seen
            seen.add(j)
        start=ptr
        c=142.+(i+.5)*.25/parts
        ymax=math.sin(.5*(w+.125/parts))+1.e-12
        v=(c/251.)**2
        init=[0.,1.,-ymax,ymax,0.,v]+[x for t in limits for x in (-2*t,2*t)]
        for sign in (-1,1):
            geom=sign*angle(c)
            queue=[(init,0)]
            while queue:
                box,depth=queue.pop()
                assert depth<=cap
                if ptr<len(a):
                    row=a[ptr]
                    if row[0]==parts and row[1]==i and row[2]==sign and row[-2]==depth and abs(row[3]-box[0])<1.e-12 and abs(row[4]-box[1])<1.e-12 and max(abs(row[3:-2]-box))<1.e-11:
                        ptr+=1;continue
                if static_box(box,geom):
                    excluded+=1;continue
                size=[k*(box[2*j+1]-box[2*j])for j,k in enumerate(split)]
                ind=2*size.index(max(size))
                mid=(box[ind]+box[ind+1])*.5
                left=box.copy();left[ind+1]=mid
                right=box.copy();right[ind]=mid
                queue.extend([(right,depth+1),(left,depth+1)])
                branches+=1
        assert ptr-start==used,(case,job,i,ptr,start,used)
    assert seen==set(range(64,864))
    assert ptr==len(a)==meta['N'] and excluded==meta['excluded']
    assert branches+ptr+excluded==meta['count']
    print(job,case,'panels',len(meta['panels']),'scored',ptr,'static exclusions',excluded)
    return ptr
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    count=sum(audit(case,job) for case in ('free','mass')for job in ('reference','dense'))
    assert count==953691
    print('PASS: all lag panels, phase signs, static exclusions and continuous boxes.')
