"""Stationary cubic exchange and condition numbers. Run in the companion research bundle."""
import sys,csv
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,FancyArrowPatch
from matplotlib.ticker import NullLocator
here=Path(__file__).resolve().parent
figpath=here.parent/"build/figures"
figpath.mkdir(parents=True,exist_ok=True)
ink='#142E37';gray='#51636C';gray2='#87979D';light='#D9E0E2';teal='#006A70';tealf='#D9EEEB';rust='#BB4828';rustf='#F9E6DA';blue='#2C5F9E';gold='#9F6823';purple='#79549E'
mpl.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','axes.spines.top':False,
 'axes.spines.right':False,'axes.edgecolor':ink,'axes.linewidth':.65,'axes.labelcolor':ink,'font.size':10,
 'axes.titlesize':11,'axes.titlelocation':'left','axes.titlepad':5,
 'axes.labelsize':10.5,'text.color':ink,'xtick.color':ink,'ytick.color':ink,
 'xtick.direction':'out','ytick.direction':'out','xtick.major.width':.65,'ytick.major.width':.65,
 'xtick.labelsize':9.3,'ytick.labelsize':9.3,'xtick.major.pad':3,'ytick.major.pad':3,
 'legend.fontsize':9,'legend.frameon':False,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'path',
 'lines.solid_capstyle':'round','savefig.facecolor':'white','figure.dpi':130})
def save(fig,name):
    fig.savefig(figpath/(name+".pdf"),pad_inches=.03,dpi=196,metadata={"Creator":"Matplotlib","CreationDate":None,"ModDate":None})
    plt.close(fig)
def hgrid(ax):
    ax.grid(axis='y',lw=.45,color=light);ax.set_axisbelow(True)
def conditioning():
    fig,ax=plt.subplots(figsize=(3.42,2.45))
    fig.subplots_adjust(left=.173,right=.962,bottom=.202,top=.963)
    sys.path.insert(0,str(here.parent/'stationary'))
    from response_map import raw,y,sp
    W=sp.Matrix.vstack(raw('O'),raw('R'))[[0,3,4,5,7],:]
    X=sp.lambdify(y,W,'numpy')
    A=np.eye(5);A[:2,:2]-=[3,1];A[2:,2:]-=[1,2,1]
    grid=np.linspace(.008,.999,280)
    B=np.stack([A@X(t*t) for t in grid])
    gn=B/np.linalg.norm(B,axis=2)[:,:,None]
    ax.plot(grid,np.linalg.cond(gn),color=teal,lw=1.55)
    z=np.array([.15,.30,.55,.8,.92])
    m=np.stack([A@X(t*t) for t in z])
    c=np.linalg.cond(m/np.linalg.norm(m,axis=2)[:,:,None])
    ax.plot(z,c,'o',mfc='white',mec=teal,ms=4.,mew=1.)
    ax.set(xlim=(0,1),yscale='log',ylim=(5,3500))
    ax.set_xlabel(r'Black-hole spin $|\chi|$',fontsize=9.8);ax.set_ylabel(r'Condition number $\kappa_2$',fontsize=9.7,labelpad=2)
    ax.text(.18,.81,'Five raw logarithms',ha='left',va='top',fontsize=9.3,transform=ax.transAxes)
    ax.text(.18,.69,'Rows normalized to unit length',color=gray,ha='left',va='top',fontsize=8,transform=ax.transAxes)
    ax.tick_params(labelsize=8.5);ax.yaxis.set_minor_locator(NullLocator());hgrid(ax)
    save(fig,'conditioning')
if __name__=='__main__':
    conditioning()
