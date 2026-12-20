"""Blind extraction from five independently projected radial logs.
Only the 'raw' field and the temporary power shift are read from each of the
five deformed solves. No generated expectations are used in the inversion.
"""
from response_map import *
import numpy as np
import re,csv
u=sp.Symbol("u")
def getB(label,m,var='mix'):
    a=json.loads((d.parent/'tests'/f'external_{var}_{label}{abs(m)}.json').read_bytes())
    def parse(v):
        assert re.fullmatch(r'[0-9u^ *+/.-]+',v)
        return sp.sympify(v.replace('^','**'),locals={'u':u})
    z=sp.cancel(parse(a['raw'])/parse(a['scale']))
    # The direct solver computes positive output m. A positive test is the
    # conjugate of this. All fields obey the reality condition u=i chi.
    return z.subs(u,-u) if m>0 else z
def reduce(z):
    p=sp.Poly(sp.cancel(z),u,domain='QQ')
    return (sum(p.nth(2*i)*(-y)**i for i in range(16)),sum(p.nth(2*i+1)*(-y)**i for i in range(16)))
def channels(t,var):
    data=sp.Matrix([2*getB(t,m,var)/u for m in tags[t]])
    return (data-sp.ones(4,1)*sum(data)/3).applyfunc(sp.cancel)
def matrix(t):
    return raw(t)
def solve(labels='OR',var='mix'):
    # labels O,R. Rows include signs for imaginary parts after conversion to
    # the positive-m convention. Issue no prior assumption tying two channels.
    W=sp.Matrix.vstack(*[matrix(t) for t in labels])
    choose=[0,3,4,5,7]
    M=W[choose,:]
    sig=[sp.sign(n)for t in labels for n in tags[t]]
    data=sp.Matrix.vstack(*[channels(t,var)for t in labels])
    a=sp.Matrix([reduce(x)[0]for x in data])
    b=sp.Matrix([reduce(x)[1]*m for m,x in zip(sig,data)])
    # Three pure responses and two linear combinations in the 21 and 31 slots.
    def obj(V):
        low=(M[[0,2],:2].inv()*V[[0,4],:]).applyfunc(sp.factor)
        return low.col_join(sp.Matrix([sp.factor(V[j]/W[j,k])for j,k in [(3,2),(7,3),(5,4)]]))
    reals=obj(a);imags=obj(b)
    assert (W*reals-a).applyfunc(sp.expand).is_zero_matrix
    assert (W*imags-b).applyfunc(sp.expand).is_zero_matrix
    print('Recovered coefficients for',modes,'eta = real + i chi * slope')
    print(reals.T, imags.T)
    assert list(reals)==[R(j,6)for j in (2,3,4,5,1)]
    assert list(imags)==[R(j,8)for j in (1,-2,2,-1,-1)]
    # Out-of-sample: predict all rows and phases for H and J with two fresh
    # quartets never used to choose the solution of the inverse problem.
    for t in 'HJ':
        X=channels(t,var);Dg=sp.diag(*map(sp.sign,tags[t]))
        r=matrix(t)
        assert (r*reals-sp.Matrix([reduce(z)[0]for z in X])).applyfunc(sp.expand).is_zero_matrix
        assert (Dg*r*imags-sp.Matrix([reduce(z)[1]for z in X])).applyfunc(sp.expand).is_zero_matrix
        print(t, 'all four entries predicted')
    # Raw R contrast. No unknown response is used in the data.
    Rval=sum((c*getB('R',m,var)for c,m in [(1,2),(-1,1),(-1,-5)]))
    check=sp.factor(Rval/(3*u/2)-sum(W[5,:]).subs(y,-u*u)*(reals[4]+u*imags[4]))
    assert check==0,check
    # Independent decay uses the actual linear wave. Validate cancellation.
    T=W[4:,:];C=sp.diag(*map(sp.sign,tags["R"]))
    beta=(T*reals-u*C*T*imags).subs(y,-u*u)*u/2
    b1=getB('R',1,var)+beta[0];b5=getB('R',-5,var)+beta[3]
    chk=sp.factor(reduce((b1+b5)/u)[0]+2*sum(T[1,:])*reals[4])
    assert chk==0
    print('R ratio of raw logs and absorption at 22 passed')
    return M
def numeric(M):
    # Conditioning in the raw B coordinates includes the exchange transform.
    test=[]
    # rows = X1-S, X3-S for O, X1-S,X2-S,X5-S for R
    A=np.eye(5)
    A[:2,:2]-=[3,1];A[2:,2:]-=[1,2,1]
    U=np.diag([1,-1,1,1,-1])
    for x in [.01,.02,.05,.1,.15,.2,.22896730177,.3,.37,.5,.55932920719,.6,.7,.8,.9,.92,.95,.99,.9999]:
        p=np.array(M.subs(y,x*x),float)
        w=np.linalg.norm(p,axis=1)
        q=A@p;v=A@U@p
        P=q/np.linalg.norm(q,axis=1)[:,None]
        V=v/np.linalg.norm(v,axis=1)[:,None]
        rr=np.array(matrix('R').subs(y,x*x),float)
        oo=np.array(matrix('O').subs(y,x*x),float)
        wa=rr[1,4]*2/-rr[3,3]
        test.append(dict(spin=x,kappa_row_X=np.linalg.cond(p/w[:,None]),kappa_norm_B_abs=np.linalg.cond(P),kappa_norm_B_elastic=np.linalg.cond(V),
          kappa_B_abs=np.linalg.cond(q),kappa_B_elastic=np.linalg.cond(v),
          O_21=-3*oo[0,0]/oo[3,2],O_31=-3*oo[0,1]/oo[3,2],
          R_21=-rr[0,0]/rr[3,3],R_31=-rr[0,1]/rr[3,3],R_22=wa))
    folder=d.parents[1]/'build'/'stationary'
    folder.mkdir(exist_ok=True,parents=True)
    with (folder/'conditioning.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,list(test[0]));w.writeheader();w.writerows(test)
if __name__=='__main__':numeric(solve())
