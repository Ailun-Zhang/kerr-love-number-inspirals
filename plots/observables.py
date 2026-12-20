"""Observation-time and angular-momentum figures, in physical print dimensions.
The colored bands join the same harmonic under two different normalizations.
"""
from pathlib import Path
import csv, json, math
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch, Polygon
from matplotlib.ticker import FuncFormatter,NullLocator
from matplotlib import patheffects as pe
root=Path(__file__).resolve().parents[1]; out=root/'build/figures'; dat=root/'data'
out.mkdir(parents=True,exist_ok=True)
ink='#1c2b3e'; cold='#274775'; blue='#1b5989'; teal='#087775'; warm='#ba4320'; gold='#aa590b'
grey='#566977';light='#b8c4cb'; fog='#e3eaed'
plt.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','pdf.fonttype':42,
    'font.size':9.,'axes.unicode_minus':True,'axes.edgecolor':ink,'text.color':ink,
    'axes.labelcolor':ink,'axes.linewidth':.60,'axes.labelsize':9.35,
    'xtick.color':ink,'ytick.color':ink,'xtick.labelsize':8.45,'ytick.labelsize':8.45,
    'xtick.major.size':2.8,'ytick.major.size':2.8,'xtick.major.width':.6,'ytick.major.width':.6,
    'xtick.major.pad':2.8,'ytick.major.pad':2.4,'lines.solid_capstyle':'round','path.simplify':False,
    'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white'})
def save(f,name):
    f.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.03,metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None})
    plt.close(f)
def at(a,x,y,txt,**k):
    d=dict(fontsize=8.7,ha='center',va='center',color=ink,clip_on=False);d.update(k)
    return a.text(x,y,txt,**d)
def line(a,x,y,X,Y,c=ink,lw=.7,**k):
    return a.plot([x,X],[y,Y],lw=lw,c=c,**k)
def rect(a,x,y,w,h,col,alpha=1.,layer=1):
    a.add_patch(Rectangle((x,y),w,h,facecolor=col,lw=0,alpha=alpha,zorder=layer))
def panel(f,left,bottom,width,height):
    w,h=f.get_size_inches()
    return f.add_axes([left/w,bottom/h,width/w,height/h])
def pastel(c,t):
    return tuple(np.array(mpl.colors.to_rgb(c))*(1.-t)+t)
def memory():
    from scipy.interpolate import BSpline
    from scipy.integrate import quad
    data=json.loads((dat/'smooth_frozen.json').read_text())['49']
    small=json.loads((dat/'equal.json').read_text())
    weights=np.array(small['taps']); impulses=np.array([199.5,200.,200.5])
    s=np.array(data['t']); q=np.array(data['q'])
    B=BSpline.basis_element(np.arange(-3.,4.),extrapolate=False)
    mesh=np.linspace(151.,249.,4901)
    density=np.nan_to_num(B(mesh[:,None]-s[None,:]))@q
    pos=lambda u:np.exp(1j*np.asarray(u)[...,None]*impulses)@weights
    wide=lambda u:np.exp(1j*np.asarray(u)[...,None]*s)@q*np.sinc(np.asarray(u)/(2*np.pi))**6
    assert abs(pos(-.5)-wide(-.5))<1.e-12
    assert abs(np.trapezoid(density*np.exp(-.5j*mesh),mesh)-wide(-.5))<1.e-11
    assert abs(abs(wide(-.375))-.000719018)<1.1e-8
    assert abs(abs(weights).sum()-np.trapezoid(abs(density),mesh))<1.6e-6
    z=np.load(dat/'orbit.npz',allow_pickle=False);freq=z['freq'][:,0]-.5;power=z['W'][:,:,0].sum(axis=0)
    left,right=freq[power>0].min(),freq[power>0].max()
    print('transfer at stationary frequency',wide(-.5),pos(-.5),'frequency range',left,right)
    f=plt.figure(figsize=(7.02,2.82))
    top=panel(f,.43,1.718,1.87,.763);bottom=panel(f,.43,.38,1.87,.822)
    a=panel(f,3.03,.38,3.89,2.101)
    for b,y0,y1 in [(top,-6.6,5.3),(bottom,-8.4,6.0)]:
        b.set_ylim(y0,y1);b.set_yticks([-5,0,5]);b.axhline(0,color=light,lw=.6)
        b.set_yticklabels(['−5','0','5']);b.tick_params(labelsize=8.2)
    top.set(xlim=(199.16,200.84),xticks=impulses)
    top.set_xticklabels(['199.5','200','200.5'])
    top.vlines(impulses,0,weights*100,colors=blue,lw=1.42)
    top.plot(impulses,weights*100,'o',ms=4.56,mec='white',mew=.45,mfc=blue)
    top.set_ylabel(r'Weight ($10^{-2}$)',labelpad=1.3,fontsize=8.8)
    at(top,200.72,3.16,'short',ha='right',color=blue,fontsize=8.8)
    bottom.set(xlim=(150,250),xticks=[150,175,200,225,250])
    bottom.set_ylabel(r'$M\,d\mu/dt$ ($10^{-3}$)',labelpad=1.25,fontsize=8.8)
    bottom.set_xlabel(r'Return delay $t/M$',labelpad=1.)
    bottom.plot(mesh,1000*density,c=warm,lw=1.04)
    bottom.fill_between(mesh,0,1000*density,fc=warm,alpha=.11,lw=0)
    at(bottom,153.5,-5.85,'extended',ha='left',color=warm,fontsize=8.65)
    p=np.linspace(-.55,-.225,1320)
    a.set(xlim=(p.min(),p.max()),ylim=(7.3e-5,.169),xticks=[-.5,-.45,-.4,-.35,-.3,-.25])
    a.set_yscale('log');a.yaxis.set_minor_locator(NullLocator())
    a.set_xticklabels(['−0.50','−0.45','−0.40','−0.35','−0.30','−0.25'])
    a.set_xlabel(r'Corotating frequency $Mp$',labelpad=1.)
    a.set_ylabel(r'Return amplitude $|\widehat\mu(p)|$',labelpad=1.55)
    a.axvspan(left,right,color='#f3f1e5',alpha=.98,lw=0)
    a.plot(p,abs(pos(p)),c=blue,lw=1.25);a.plot(p,abs(wide(p)),c=warm,lw=1.21)
    a.axvline(-.5,c=grey,ls=(0,(1.35,2.55)),lw=.59,zorder=1)
    a.plot(-.5,abs(wide(-.5)),'o',ms=5.55,mec='white',mew=.74,mfc=ink,zorder=5)
    at(a,-.504,.0083,'static',ha='right',fontsize=8.4)
    at(a,-.504,.0049,'0.0270',ha='right',fontsize=8.4)
    a.add_patch(FancyArrowPatch((left+.0025,.072),(right-.003,.072),arrowstyle='-|>',
       mutation_scale=6.2,lw=.79,color='#876e24'))
    at(a,(left+right)/2,.105,r'Four years of the $(0,0,2)$ harmonic',color='#725819',fontsize=8.63)
    line(a,-.375,abs(pos(-.375)),-.375,abs(wide(-.375)),grey,.58,ls=(0,(1.5,1.7)))
    for fn,c in [(pos,blue),(wide,warm)]:
        a.plot(-.375,abs(fn(-.375)),'o',mfc=c,mec='white',mew=.62,ms=4.68)
    at(a,-.368,.0115,'0.0221',ha='left',color=blue,fontsize=8.25)
    at(a,-.369,.000405,r'$7.19\times10^{-4}$',ha='left',color=warm,fontsize=8.35)
    at(a,-.231,.026,'short',ha='right',color=blue,fontsize=8.6)
    at(a,-.277,.0034,'extended',ha='center',color=warm,fontsize=8.5)
    at(top,199.16,8.32,'(a)  Two delay distributions',ha='left',fontsize=9.35,weight='bold')
    at(a,p.min(),.344,'(b)  One static response',ha='left',fontsize=9.35,weight='bold')
    save(f,'memory')

def phase_ring(ax,x,y,m,tone,r=.29):
    """Harmonic field along the equator with separate signs, no spin or motion implied."""
    c,s=np.cos,np.sin
    n=abs(m)
    for j in range(2*n):
        t=np.linspace(-.5*np.pi/n,.5*np.pi/n,100)
        th=t+j*np.pi/n
        R=r*(.435+.565*c(n*t))
        base=np.array(mpl.colors.to_rgb(tone))
        shade=base if j%2==0 else pastel(tone,.70)
        inner=.43*r
        a0=np.r_[th,th[::-1]]; rr=np.r_[R,np.full_like(t,inner)]
        ax.fill(x+rr*c(a0),y+rr*s(a0),c=shade,lw=0,zorder=2)
        ax.plot(x+R*c(th),y+R*s(th),c=tone,lw=.47,alpha=.8 if j%2==0 else .55,zorder=3)
        ax.plot(x+(inner+.025*r)*c(th),y+(inner+.025*r)*s(th),c=tone,lw=.3,zorder=3)
    ax.add_patch(Circle((x,y),.42*r,fc='white',ec=tone,lw=.5,zorder=6))
    at(ax,x,y,('$+%d$'%m if m>0 else '$%d$'%m),color=tone,fontsize=8.45 if r>.26 else 7.75,zorder=7)

def path(a,u,v,c,lw=1.24,head=7.8,dash=None,curve=0.,gap=1.8):
    a.add_patch(FancyArrowPatch(u,v,connectionstyle='arc3,rad='+str(curve),arrowstyle='-|>',
      mutation_scale=head,edgecolor=c,facecolor=c,lw=lw,linestyle='-' if dash is None else (0,dash),
      shrinkA=gap,shrinkB=gap,zorder=4))
def exchange():
    f=plt.figure(figsize=(7.04,2.34));a=f.add_axes([0,0,1,1])
    a.set(xlim=(0,7.04),ylim=(0,2.34));a.axis('off');a.set_aspect('equal')
    Y=1.17
    x=lambda m:1.80+.858*m
    y0=.405;y1=1.93
    l=x(-1);r=x(5)
    for m in range(-1,6):
        line(a,x(m),.116,x(m),2.22,'#e2e8eb',.52,zorder=0)
    for x0 in [0,2]:
        line(a,x(x0)+.05,Y,x(x0+1)-.25,Y,ink,1.15)
        path(a,(x(x0+1)+.24,Y),(x(x0+2),Y),ink,1.29,9,gap=2.1)
        a.add_patch(Circle((x(x0+1),Y),.248,fc='white',ec='none',zorder=1.5))
        phase_ring(a,x(x0+1),Y,2,ink,.221)
        at(a,x(x0+1),Y+.337,r'$g_{22}$',ha='center',fontsize=10)
    for m in [0,2,4]:
        a.plot(x(m),Y,marker='o',ms=4.55,mfc=ink,mew=.35,mec='white',zorder=6)
        at(a,x(m),Y-.152,str(m),fontsize=9.35,color=grey)
    at(a,x(-1)-.025,Y,r'$m$',fontsize=10.2,color=ink,ha='right')
    line(a,x(-1)+.025,Y,x(0)-.05,Y,light,.61)
    line(a,x(4)+.05,Y,x(5)+.043,Y,light,.61)
    for m in [-1,5]:
        line(a,x(m),Y-.038,x(m),Y+.038,grey,.47,zorder=1)
    p=(x(0),Y);E=(x(4),Y);tip=(x(5),y1);back=(x(-1),y0)
    path(a,E,tip,teal,1.5,9,gap=4.9)
    path(a,E,back,warm,1.5,9,curve=-.195,gap=4.9)
    path(a,tip,p,warm,1.15,8.2,(3.5,2.3),.215,5.)
    path(a,back,p,teal,1.15,8.2,(3.5,2.3),.032,5.)
    for node,col in [(tip,warm),(back,teal)]:
        a.plot(*node,'o',ms=8.4,mec=col,mew=1.1,mfc='white',zorder=6)
        a.plot(*node,'o',ms=3,mec=col,mew=0,mfc=col,zorder=7)
    wb=dict(fc='white',ec='none',pad=.8)
    at(a,x(2.24),2.218,r'$\bar g_{55}\;(-5)$',fontsize=10.3,color=warm,zorder=6,bbox=wb)
    at(a,x(4.55)+.016,Y+.195,r'$g_{31}\;(+1)$',fontsize=10.3,color=teal,ha='left',bbox=wb)
    at(a,x(-.52)-.085,Y-.239,r'$g_{31}\;(+1)$',fontsize=10.3,color=teal,ha='right',bbox=wb)
    at(a,x(1.74),.14,r'$\bar g_{55}\;(-5)$',fontsize=10.3,color=warm,bbox=wb)
    phase_ring(a,.405,.47,-1,teal,.35)
    phase_ring(a,6.624,1.931,5,warm,.34)
    at(a,.4,.96,r"$\beta'_{1}$",color=teal,fontsize=12.)
    at(a,6.599,1.393,r"$\beta'_{-5}$",color=warm,fontsize=12.)
    save(f,'exchange')


def recovery():
    """Two analyses of the same injection; uncertainty bars refer to different ensembles."""
    values=np.genfromtxt(dat/'recovery_reference.csv',delimiter=',',names=True)
    assert values.size==10 and np.min(values['draws'])==4096
    fig=plt.figure(figsize=(7.07,2.94))
    for col,(edge,label) in enumerate([(.2,r'(a)  One profile, 0.20 Hz'),(.05,r'(b)  Two profiles, 0.05 Hz')]):
        a=panel(fig,.527+3.53*col,.66,2.925,1.935)
        a.set(xticks=[.95,1,1.05],xlim=(.932,1.068),ylim=(-.57,4.57),yticks=[])
        a.set_xticklabels(['0.95','1.00','1.05'])
        a.spines['left'].set_visible(False)
        a.spines[['left','right','top']].set_visible(True)
        a.tick_params(direction='in',top=True)
        a.axhline(1.5,color=light,lw=.55,ls=(0,(1.35,2.35)),zorder=0)
        a.axvline(1,c=grey,lw=.56,ls=(0,(2,2)),zorder=1)
        at(a,-.16,1.108,label,weight='bold',ha='left',fontsize=9.65,transform=a.transAxes)
        for j,(profile,sign) in enumerate(((0,0),(200,1),(200,-1),(238,1),(238,-1))):
            m,=values[(values['profile']==profile)&(values['strength']==sign)&(values['edge']==edge)]
            c=ink
            y=4-j
            err=profile==238 and col==0
            at(a,.928,y,'Kerr' if not profile else (r'$+\mu_{%s}$' if sign>0 else r'$-\mu_{%s}$')%profile,
               ha='right',fontsize=8.88,color=c)
            # Synthetic truths are exactly the same on both panels. Offset the presentation vertically.
            c=warm if err else ink
            yy=y-.145
            line(a,m['truth'],y-.242,m['truth'],y+.255,blue,1.32,zorder=2,solid_capstyle='butt')
            line(a,m['p05'],yy,m['p95'],yy,'#aeb4b8',4.06,zorder=3,solid_capstyle='butt')
            line(a,m['p50'],yy-.083,m['p50'],yy+.083,ink,.74,zorder=4)
            yy=y+.132
            line(a,m['lo'],yy,m['hi'],yy,c,1.2,ls='-',zorder=4)
            for e in ('lo','hi'):
                line(a,m[e],yy-.072,m[e],yy+.072,c,.92,zorder=4)
            a.plot(m['response'],yy,marker='o',mfc='white' if err else c,mec=c,mew=.99,ms=3.94,zorder=5)
            if err:
                rt=m['truth']<1
                x0=m['truth']+(.0016 if rt else -.0016)
                x1=(m['lo']-.002 if rt else m['hi']+.002)
                line(a,x0,yy,x1,yy,c,.65,ls=(0,(1.44,1.98)))
        a.set_xlabel(r'Inferred torque ratio $\mathcal{C}_{22}$',labelpad=.79)
    ax=fig.add_axes([0,0,1,.07]);ax.set(xlim=(0,7.07),ylim=(0,1));ax.axis('off')
    line(ax,.145,.14,.145,.86,blue,1.31)
    at(ax,.22,.46,'input',ha='left',fontsize=8.5)
    line(ax,.967,.47,1.29,.47,ink,1.02);ax.plot(1.125,.47,'o',ms=3.9,color=ink)
    at(ax,1.39,.46,'fit to mean and interval',ha='left',fontsize=8.5)
    line(ax,3.06,.47,3.38,.47,warm,1.02)
    ax.plot(3.22,.47,'o',mec=warm,mfc='white',ms=4.0,mew=.83)
    at(ax,3.48,.46,'outside fit family',ha='left',fontsize=8.5)
    line(ax,4.866,.47,5.18,.47,'#aeb4b8',4.05,solid_capstyle='butt')
    line(ax,5.04,.14,5.04,.82,ink,.75)
    at(ax,5.27,.46,'5th to 95th percentiles',ha='left',fontsize=8.5)
    save(fig,'recovery')


def design():
    d=np.genfromtxt(dat/'design_reference.csv',delimiter=',',names=True,encoding='utf8',dtype=None)
    q=d[(d['track']=='cut')&(d['edge']<=.1001)]
    t=d[d['track']=='extra']
    ref=q[q['edge']==.09][0];eqx=ref['relative']
    common=t[abs(t['relative']-eqx)<1.e-11][0]
    assert common['success']>.9753 and ref['d']<2.
    f=plt.figure(figsize=(3.40,3.49))
    a=panel(f,.44,1.91,2.872,1.44)
    b=panel(f,.44,.368,2.872,1.445)
    for ax in (a,b):
        ax.set(xlim=(1.012,.611),xticks=[1.,.9,.8,.7])
        ax.axvspan(eqx-.003,eqx+.003,lw=0,fc='#d9dcdf')
        ax.spines[['top','right']].set_visible(True)
        ax.tick_params(axis='both',direction='in',top=True,right=True,labelsize=8.25)
    a.tick_params(labelbottom=False)
    b.set_xticklabels(('1.0','0.9','0.8','0.7'))
    a.set_ylim(0,10.6);a.set_yticks([0,2,4,6,8,10])
    a.set_ylabel(r'Projected response $d$',labelpad=1.)
    b.set_ylim(-.053,1.09);b.set_yticks([0,.25,.5,.75,1.])
    b.set_yticklabels(['0','.25','.50','.75','1'])
    b.set_xlabel(r'Retained signal-to-noise ratio $\rho/\rho_0$',labelpad=.94)
    b.set_ylabel('Success lower bound',labelpad=1.2)
    for z,cc,sym in [(t,blue,'s'),(q,warm,'o')]:
        a.plot(z['relative'],z['d'],lw=1.04,c=cc,marker=sym,ms=3.38,mfc=cc,mec=cc,mew=.38)
        b.plot(z['relative'],z['success'],lw=1.04,c=cc)
        for x,yv in zip(z['relative'],z['success']):
            b.plot(x,yv,marker=sym,ms=3.6,mfc=cc if yv>0 else 'white',mec=cc,mew=.72)
    for pt,cc in [(common,blue),(ref,warm)]:
        a.plot(pt['relative'],pt['d'],marker='o',ms=5.79,mfc=cc,mec='white',mew=.63,zorder=9)
    a.plot(1.,q[0]['d'],'D',ms=4.1,c=ink,zorder=7)
    b.plot(1.,q[0]['success'],'D',ms=4.1,c=ink,zorder=7)
    at(a,.964,9.75,'Added noise below 0.20 Hz',color=blue,fontsize=8.23,ha='left')
    at(a,.772,7.72,'+75%',fontsize=7.9,color=blue)
    at(a,eqx,8.43,'+44.7%',fontsize=8,color=blue,bbox=dict(fc='white',pad=.45,ec='none'))
    at(a,.936,.95,'Raised cutoff (Hz)',color=warm,fontsize=8.3)
    at(a,.926,5.91,'0.070',ha='left',color=warm,fontsize=8.)
    at(a,.884,3.80,'0.080',ha='left',color=warm,fontsize=8.)
    at(a,.822,1.11,'0.090',color=warm,ha='left',fontsize=8.12)
    line(a,.824,1.33,.832,1.75,warm,.57)
    at(a,.64,.89,'(a)',color=ink,fontsize=8.7,weight='bold')
    at(b,.979,.215,'0.075 Hz',fontsize=8.1,color=warm)
    line(b,.945,.189,.918,.036,warm,.53)
    at(b,.64,.087,'(b)',color=ink,fontsize=8.7,weight='bold')
    at(b,.742,.245,'equal power',color=grey,fontsize=8.27)
    line(b,.806,.245,eqx,.245,grey,.55)
    save(f,'sensitivity')

if __name__=='__main__':
    design()
    recovery()
    memory()
    exchange()
