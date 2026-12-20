"""High-precision noncentral chi-square tails with a geometric upper bound on discarded Poisson mass."""
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
getcontext().prec=80
N=350000;M=1103*93*12
def tail(r,nu):
    v=D(nu)**2/2;x=D(r)**2/2
    wt=(-v).exp();t=(-x).exp();prob=t
    for j in range(1,8):
        t=t*x/j;prob+=t
    survival=prob*wt
    for k in range(1,513):
        t=t*x/(7+k);prob+=t
        wt=wt*v/k;survival+=wt*prob
    err=wt*v/513/(1-v/514)
    assert err<D('1e-80')
    return survival,err
def main():
    # Remaining perturbation is orthogonal to these three shapes in the weighted phase metric.
    # Charge .00001 for numerical departures from exact orthogonality.
    d=((D('53.564')*D('13.35')/1102)**2+(D('59.314')/92)**2+
       (D('7.126')/11)**2+D('.852')**2).sqrt()+D('.00001')
    K=D('1.05')*(d+D('.031'))+D('.0001')
    A=D('.95')*(D('15.348')-D('.187')-D('.18')-D('.031')-D('.001')-D('.852'))
    assert K<D('1.52') and A>D('13.38') and M==1230948
    print('residual',d,'Kerr',K,'alternative',A,'templates',M)
    for r,b in [('8.70','0'),('8.61','.10')]:
        t,e=tail(r,D('1.52')+D(b));s,_=tail(r,D('13.38')-D(b))
        wrong=M*(1-s)+D('1.e-56');success=1-N*(t+e)-D('1.e-56')
        print('threshold',r,'extra',b,'false narrow <=',wrong.quantize(D('1.e-15'),rounding=ROUND_CEILING),
          'success >=',success.quantize(D('1.e-15'),rounding=ROUND_FLOOR))
        assert wrong<D('.05') and success>D('.95')
if __name__=='__main__':main()
