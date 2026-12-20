"""Exterior shell response map in quadratures. Neutral Kerr, M=1, y=chi^2 in (0,1).
Source legs are physical complete mass 31,33,55,22, including the 21 channel.
First letter is a quartet name, plus/minus is the sign of each TEST wave m.
Set the spin response of each *separated* mass or current radiative wave to
K'_lm=eta_lm K_lm with reality across +/- m. Paired entries include all factorials.
"""
from pathlib import Path
import json
import sympy as sp
d=Path(__file__).parent/'radial'
y=sp.Symbol('y', real=True)
R=sp.Rational
modes=(21,31,33,55,22)
weights={1:R(16,75),3:R(16,5),2:R(8,3),5:R(256,63)}
tags={'O':[1,1,1,-3],'H':[-1,-1,-3,5],'J':[3,3,-1,-5],'R':[1,2,2,-5],'B':[-1,2,2,-3]}
def pol(a):
    return sum(R(n)*y**k for k,n in enumerate(a))
def row(tag,signed_m):
    m=abs(signed_m)
    p=json.loads((d/(tag+str(m)+('15'if tag in 'HJR' else '13')+'.json')).read_bytes())
    out=[0 for _ in modes]
    assert sp.expand(sum(pol(v) for v in p['components'].values())-pol(p['folded']))==0
    for l,q in p['components'].items():
        out[modes.index(10*int(l)+m)]=sp.factor(-2*signed_m*weights[m]*p['multiplicity']*pol(q))
    return sp.Matrix(1,len(out),out)
# Each row is beta^K_i/(i chi) by separated component.
def raw(label):
    return sp.Matrix.vstack(*(row(label,m)for m in tags[label]))
def matrices(labels):
    blocks=[raw(t) for t in labels]
    C=sp.Matrix.vstack(*(sp.ones(1,4)*b for b in blocks))
    part=sp.Matrix.vstack(*(sp.diag(*[sp.sign(m) for m in tags[k]])*b for b,k in zip(blocks,labels)))
    assert (C*sp.ones(5,1)).applyfunc(sp.expand).is_zero_matrix
    return C.applyfunc(sp.factor),part
if __name__=='__main__':
    mat,W=matrices('OHJR')
    print('modes',modes)
    print('simple rows',mat[:2,:])
    for k in [2,3,4]:
        p=sp.factor(mat[:k,:k].det(method='domain-ge') if k==2 else mat[:k,[0,1,3,4][:k]].det(method='domain-ge'))
        print('minor',k,p)
        if p:print('zero set',sp.nroots(p, maxsteps=400)if sp.degree(p,y)<3 else [(str(u),l) for u,l in sp.intervals(p,eps=sp.Rational(1,10**6),inf=0,sup=1)])
    for ij in [[0,4],[0,8],[4,8],[0,12]]:
        print('m1',ij,sp.factor(W[[i if i!=8 else 10 for i in ij],:2].det()))
    for j in (1,3,5):
        print('J%d'%j,sp.factor(sum(row('J',j))))