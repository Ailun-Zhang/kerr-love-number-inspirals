"""Plot duration bounds and the two-band comparison."""
from pathlib import Path
import json,csv,math
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as p
from matplotlib.ticker import FixedLocator,FuncFormatter,NullLocator
from matplotlib import patheffects as pe
root=Path(__file__).resolve().parents[1]
dest=root/'build/figures'
dat=root/'data'
dest.mkdir(exist_ok=True,parents=True)
blue='#006aa5';dark='#192c38';gold='#c64c0d';green='#007d79';grey='#506670';grid='#c6d0d5'
p.rcParams.update({'font.size':9.4,'font.family':'STIXGeneral','mathtext.fontset':'stix','axes.unicode_minus':True,
 'axes.edgecolor':dark,'axes.linewidth':.64,'axes.labelcolor':dark,'axes.labelsize':10,'xtick.color':dark,'ytick.color':dark,
 'xtick.major.width':.58,'ytick.major.width':.58,'xtick.major.pad':2.5,'ytick.major.pad':3,'xtick.major.size':2.7,'ytick.major.size':2.7,
 'text.color':dark,'legend.fontsize':8.3,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','path.simplify':False,'lines.solid_capstyle':'round','axes.formatter.useoffset':False})
def save(fig,name):
    fig.savefig(dest/(name+'.pdf'),bbox_inches='tight',pad_inches=.018,metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None})
    p.close(fig)
def axis(ax,xt=None,yt=None):
    ax.spines[['top','right']].set_visible(False)
    if xt is not None:ax.set_xticks(xt)
    if yt is not None:ax.set_yticks(yt)
    ax.tick_params(direction='out',labelsize=8.4)
def note(ax,x,y,txt,**kwargs):
    return ax.text(x,y,txt,**kwargs,path_effects=[pe.Stroke(linewidth=2.2,foreground='white'),pe.Normal()])
def load_csv(k):
    return np.genfromtxt(dat/(k+'.csv'),delimiter=',',names=True)
def rows(k):
    return list(csv.DictReader(open(dat/(k+'.csv'),encoding='utf8')))
def bounds():
    data=load_csv('guarantees')
    x=data['rho'];lo=data['lower_short'];hi=data['upper_long']
    th=json.loads((dat/'thresholds.json').read_text())
    xr=th['nominal'];a=th['rho_half'];b=th['rho_upper']
    fig=p.figure(figsize=(7.03,2.44))
    ax=fig.add_axes([.078,.189,.391,.69])
    ax.text(-.112,1.087,'(a)  Four years, varying signal strength',weight='bold',fontsize=9.45,transform=ax.transAxes)
    axis(ax,[0,250,500,750,1000],[0,.25,.5,.75,1])
    ax.set_xlim(0,1125);ax.set_ylim(-.04,1.065)
    ax.axhline(.95,ls=(0,(3,3)),color=grey,lw=.55)
    ax.axvline(xr,color=dark,lw=.57,ls=':')
    ax.plot(x,lo,c=blue,lw=1.32);ax.plot(x,hi,c=gold,lw=1.28)
    for yy,col in [(np.interp(xr,x,lo),blue),(np.interp(xr,x,hi),gold)]:
        ax.plot(xr,yy,'o',mec='white',mew=.5,ms=4.8,color=col,zorder=4)
    ax.text(550,.794,r'$w=0.5M$',color=blue,fontsize=9.2,ha='center')
    ax.text(550,.675,'achievable',color=blue,fontsize=8.35,ha='center')
    ax.text(930,.218,r'$w=49M$',color=gold,fontsize=9.2,ha='center')
    ax.text(932,.095,'upper limit',color=gold,fontsize=8.35,ha='center')
    ax.text(32,.867,r'$95\%$',fontsize=8,color=grey)
    note(ax,xr+40,.475,r'$\rho=355$',rotation=90,ha='center',va='center',fontsize=8.)
    ax.set_ylabel(r'Probability $p_\star$',labelpad=2)
    ax.set_xlabel(r'Nominal network signal-to-noise ratio $\rho$',labelpad=1)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,_:'%g'%x))
    records=json.loads((dat/'duration_clipped.json').read_text())
    v=[max(r[i]['limits'][1] for r in records.values())for i in (0,1,2)]
    assert v[0]<.125 and v[1]<.25 and v[2]<.94 and th['nominal_success']>.985
    rt=fig.add_axes([.638,.189,.342,.69])
    rt.text(-.27,1.087,r'(b)  Fixed $\rho\simeq355$, varying duration',fontsize=9.45,weight='bold',transform=rt.transAxes)
    rt.spines[['top','right','left']].set_visible(False)
    rt.set(xlim=(-.012,1.016),ylim=(-.5,3.65))
    rt.set_yticks([0,1,2,3],labels=['4 years','Last 7 days','Last 3 days','Last day'])
    rt.tick_params(axis='y',length=0,pad=6,labelsize=8.8)
    rt.set_xticks([0,.25,.5,.75,1])
    rt.xaxis.set_major_formatter(FuncFormatter(lambda x,_:'%g'%x))
    rt.set_xlabel(r'Allowed success probability $p_\star$',labelpad=1)
    rt.grid(axis='x',color='#dfebee',lw=.49,zorder=0) 
    for i,q in enumerate(v[::-1],1):
        rt.plot([0,q],[i,i],color='#a6d7e9',lw=5.2,solid_capstyle='butt',zorder=2)
        rt.plot([q,q],[i-.125,i+.125],color=blue,lw=1.4)
        rt.plot([0],[i],color=blue,mfc='white',mew=.5,ms=3.,marker='o')
        if i>1:rt.text(q+.042,i,('below 25%' if i==2 else 'below 12.5%'),color=blue,fontsize=8.4,ha='left',va='center',bbox=dict(fc='white',ec='none',pad=.33))
        else:rt.text(q-.025,i+.2,'below 94%',color=blue,fontsize=8.4,ha='right',va='bottom')
    rt.plot([th['nominal_success'],1],[0,0],color='#78c6b0',lw=5.2,solid_capstyle='butt')
    rt.plot([th['nominal_success']]*2,[-.125,.125],color=green,lw=1.4)
    rt.text(.925,0,'above 98.5%',color=green,weight='bold',ha='right',va='center',fontsize=8.3)
    rt.plot([0,1.],[.49,.49],ls=(0,(2,2)),lw=.53,color=grey,zorder=0)
    rt.text(.981,3.13,r'$w=0.5 M$',fontsize=8.5,va='center',ha='right',color=dark)
    save(fig,'bounds')
def band():
    rr=rows('sweep')
    fig=p.figure(figsize=(3.44,2.11));a=fig.add_axes([.141,.20,.84,.733])
    a.set_xscale('log');axis(a,[1e-9,1e-6,1e-3,1.],[0,1,2,3,4,5,6])
    a.set_ylim(-.1,6.02);a.set_xlim(1e-10,1.02);a.xaxis.set_minor_locator(NullLocator())
    a.axhline(1,ls=':',lw=.65,color=grey)
    rho2=np.array([538.92846820933,251279.8906097])**2
    xi=rho2[0]/rho2.sum();a.axvline(xi,c=grey,ls=':',lw=.6)
    base=float(rr[0]['d_over_rho'])
    for profile,col,ls in [('basic',blue,'-'),('split_basic',gold,(0,(3,2)))]:
        h=[r for r in rr if r['profile']==profile]
        f=np.array([float(r['fraction_A']) for r in h]);z=np.array([float(r['d_over_rho'])/base for r in h])
        ok=(f>0)&(f<=1)
        a.plot(f[ok],z[ok],c=col,lw=1.14,ls=ls)
    a.plot(xi,2.44841734484,'o',ms=4.6,mew=.6,mec='white',color=dark)
    a.annotate('reference',(xi,2.4484),(1.e-8,4.05),fontsize=8,arrowprops=dict(arrowstyle='->',color=grey,lw=.65))
    a.text(.00011,5.36,'shared clock',color=blue,fontsize=8.2,ha='center')
    a.text(.00012,1.62,'separate clocks',color=gold,fontsize=8.2,ha='center')
    a.set_xlabel(r'Millihertz share of $\rho^2$',labelpad=1.5);a.set_ylabel('Gain after fitting',labelpad=1.5)
    save(fig,'band')
if __name__=='__main__':bounds();band()