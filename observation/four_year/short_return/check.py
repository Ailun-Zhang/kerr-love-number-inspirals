"""Fast offline verification. Only Python's standard library and NumPy are required."""
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
import hashlib, ast
from replay import *
getcontext().prec=80
def poisson(radius,shift):
    # Noncentral chi-square(16,shift^2) as Poisson mixture of integer-shape gammas.
    x=D(radius)**2/2;q=D(shift)**2/2
    w=(-q).exp();term=(-x).exp();tail=term
    for j in range(1,8):
        term*=x/j;tail+=term
    sf=w*tail
    for k in range(1,513):
        w*=q/k
        term*=x/(k+7);tail+=term
        sf+=w*tail
    rem=w*q/513/(1-q/514)
    assert rem<D('1e-90')
    return sf,rem
def numbers():
    eps=((D('50.261')*D('13.35')/1024)**2+(D('5.166')/8)**2).sqrt()
    assert eps<D('.920') and D('1.05')*(eps+D('.031'))+D('.0001')<1
    assert D('.95')*(D('12.848')-D('.187')-D('.031')-D('.18')-D('.001'))>D('11.82')
    for T,m,u in [('8.18','11.82','1'),('8.08','11.72','1.10'),('8.05','11.68','1.14')]:
        bad=9225*(1-poisson(T,m)[0])+D('1e-60')
        good=1-100000*sum(poisson(T,u))-D('1e-60')
        assert bad<D('.05') and good>D({'8.18':'.98510','8.08':'.96459','8.05':'.95296'}[T])
        print('r',T,'false narrow at most',bad.quantize(D('1e-14'),rounding=ROUND_CEILING),'Kerr success at least',good.quantize(D('1e-14'),rounding=ROUND_FLOOR))
def inspect(job):
    f=Joint(job);cfg=f.cfg
    z=f.lines
    expected={'reference':95693,'dense':96316}[job]
    tree=walk(cfg,f.rows)
    assert tree['accept']==expected and expected<=100000
    assert abs(f.beta)<.522 and f.limits[1]<5.166 and f.speed<13.35
    assert np.max(abs(f.S.T@(f.W[:,None]*f.S)-np.diag([f.speed**2,1.])))<1.e-9
    # Independently recompute cubic Hermite retiming; observation times are scaled by q/M.
    y=z['T_ref'];t=z['T_alt'];i=np.clip(np.searchsorted(t,y,side='right')-1,0,len(t)-2)
    h=t[i+1]-t[i];s=(y-t[i])/h
    a=z['phase_alt'];v=z['omega_alt']/z['q']
    w0=(1-s)**2*(1+2*s);w1=s*(1-s)**2;w2=s*s*(3-2*s);w3=s*s*(s-1)
    alt=w0[:,None]*a[i]+(w1*h)[:,None]*v[i]+w2[:,None]*a[i+1]+(w3*h)[:,None]*v[i+1]
    assert np.max(abs((alt-z['phase_ref'])@z['J'].T-z['delta']))<1.e-8
    assert np.all(z['mask']==(z['w_ref']>0))
    amplitude=np.linalg.norm(np.sqrt(z['w_ref'])-np.sqrt(z['w_alt_at_ref']))
    assert amplitude<.030
    c16=abs(lagrange()).sum(0).max()
    raw=cfg['phase_source']
    s=raw['tail']+raw['alpha_tail']+sum(q['error']+(0. if q['keep'] else q['upper']) for q in raw['rows'])
    assert abs(s*raw['net_factor']+raw['numerical']-raw['total'])<1.e-10 and raw['total']<.187
    for label,transfer in cfg['phase_transfer'].items():
        x=transfer['op']*transfer['operator_loss_raw']+sum(transfer['components'].values())+transfer['guard']
        assert abs(x-transfer['whole_phase_error'])<1.e-11 and x<.183
        assert transfer['clock_frequency_diff']<.00021 and abs(c16-transfer['interpolation_C16'])<1.e-11
    err=c16*sum(row['observed_norm'] for row in cfg['polynomial_data'])
    err+=sum(row['observed_norm'] for row in cfg['correction_data'])
    assert abs(err-cfg['compression_bound'])<1.e-12 and err<.0004
    result=json.loads((DATA/f'checked_{job}.json').read_bytes())
    assert result['all_rows'] and result['tested']==expected and result['min_raw']>12.848
    assert result['largest_leak']<1.e-8 and result['worst_unit_error']<1.e-9
    assert result['shifted_Kerr_A105_max']<8.18
    print(job,'all static branches verified',tree,'compressed-input penalty',err,'recorded full minimum',result['min_raw'])
def hashes():
    lines=(ROOT/'SHA256SUMS').read_text(encoding='ascii').splitlines()
    for x in lines:
        h,f=x.split('  ',1)
        assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h,f
    print(len(lines),'file hashes OK')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Leave Python assertions enabled.')
    hashes()
    for f in ROOT.glob('*.py'):ast.parse(f.read_text(encoding='utf8'))
    numbers()
    for j in ('reference','dense'):inspect(j)
    print('PASS')
