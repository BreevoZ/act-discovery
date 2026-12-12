"""Publication plots generated only from measured arrays and statistical tables."""
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
from .fetch import DERIVED,ROOT

RESULTS=ROOT/'results'
FIG=ROOT/'figures'
INK='#152f43'
BLUE='#196798'
TEAL='#087c75'
RUST='#b44c25'
GREY='#677687'
AMBER='#db8926'
SKY=LinearSegmentedColormap.from_list('sky',['#193052','#245f9d','#86bdd5','#f9f7ef','#f5bb80','#c34e2e','#741f33'])
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':11,
    'text.color':INK,'axes.edgecolor':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,
    'axes.spines.right':False,'axes.spines.top':False,'axes.titlesize':11,'axes.titleweight':'bold',
    'xtick.labelsize':9,'ytick.labelsize':9,'figure.dpi':110,'savefig.bbox':'tight','savefig.pad_inches':.12,
    'legend.frameon':False,'legend.fontsize':9,'mathtext.fontset':'dejavusans','pdf.fonttype':42,
    'axes.grid':False,'lines.linewidth':1.6})


def save(fig,name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    fig.savefig(FIG/(name+'.png'),dpi=200)
    plt.close(fig)


def stacks():
    data=np.load(DERIVED/'maps.npz')
    prof=pd.read_csv(RESULTS/'radial.csv')
    fig=plt.figure(figsize=(10.4,6.1))
    g=fig.add_gridspec(2,3,width_ratios=(1.,.26,1.76),hspace=.46,wspace=.28)
    for j,(key,name,subtitle) in enumerate([
            ('SLOSH','Odd residual',r'X-ray extension points right'),
            ('ELLIPTICITY','Twofold residual',r'X-ray major axis lies horizontally')]):
        ax=fig.add_subplot(g[j,0])
        x=data['x']
        b=x.max()+(x[1]-x[0])/2
        im=ax.imshow(data[key+'_res'],origin='lower',extent=(-b,b,-b,b),vmin=-.5,vmax=.5,cmap=SKY,interpolation='none')
        ax.add_patch(Circle((0,0),1,edgecolor=INK,fill=False,lw=.8,ls=(0,(3,3)),alpha=.85))
        ax.set(xticks=[-1,0,1],yticks=[-1,0,1])
        ax.set_ylabel(r'$\Delta_\perp/R_{500}$')
        ax.set_title(f'{"ac"[j]}   {name}',loc='left',pad=8)
        ax.set_xlabel(subtitle,fontsize=9)
        ax.spines[['left','bottom']].set_visible(False)
        ax.tick_params(length=0,pad=1)
        ax=fig.add_subplot(g[j,2])
        ax.set_title('bd'[j]+r'   $m='+str(j+1)+'$ harmonic',loc='left',pad=8)
        ax.axvspan(.3,.8,color=BLUE,alpha=.07,zorder=-5,lw=0)
        ax.axhline(0,color=INK,alpha=.65,lw=.8)
        for col,err,colour,lab,off,mk in [('aligned','se',TEAL,'Aligned',-.009,'o'),('cross','cross_se',GREY,'Quadrature',.009,'s')]:
            d=prof[(prof['map']=='y')&(prof['template']==key)]
            ax.errorbar(d.r+off,d[col],d[err],label=lab,c=colour,marker=mk,ms=4,
                        mfc=colour if col=='aligned' else 'white',capsize=2,lw=1.3,
                        ls='-' if col=='aligned' else ':')
        ax.set(xlim=(0,2),ylim=(-.24,.68),xticks=np.arange(0,2.01,.25),yticks=np.arange(-.2,.61,.2))
        ax.set_ylabel(r'Compton $y$  [$10^{-6}$]')
        ax.set_xlabel(r'Projected radius  [$R_{500}$]')
        ax.grid(axis='y',alpha=.15)
        if j==0:
            ax.legend(loc='upper right',handlelength=2.6)
    cb=fig.add_axes([.371,.25,.010,.48])
    fig.colorbar(im,cax=cb,ticks=[-.5,-.25,0,.25,.5])
    cb.set_title(r'$10^6\,\Delta y$',fontsize=9,pad=8)
    save(fig,'alignment')


def harmonics():
    a=pd.read_csv(RESULTS/'primary_all.csv')
    b=pd.read_csv(RESULTS/'primary_dev.csv')
    c=pd.read_csv(RESULTS/'primary_test.csv')
    fig,ax=plt.subplots(figsize=(7.5,3.45))
    x=np.arange(4,dtype=float)
    ax.axhline(0,color=INK,lw=.8)
    for i,(df,color,label,marker) in enumerate([(b,GREY,'Development','o'),(c,TEAL,'Reserved sky','s'),(a,INK,'All clusters','D')]):
        y=df.frac.values*100
        ax.errorbar(x+(i-1)*.175,y,yerr=[y-df.frac_low*100,df.frac_high*100-y],
                    ls='none',color=color,marker=marker,ms=5,capsize=3,label=label,
                    mfc=color if i==2 else 'white',mew=1.2)
    ax.set(xticks=x,xticklabels=['Dipole','Quadrupole','Third harmonic','Fourth harmonic'],
           ylabel='Aligned amplitude [%]',ylim=(-2.5,11))
    ax.legend(loc='upper right',ncol=1)
    ax.grid(axis='y',alpha=.18)
    save(fig,'harmonics')


def orientation():
    a=pd.read_csv(RESULTS/'angle_bins.csv')
    b=pd.read_csv(RESULTS/'angle_audit.csv')
    fig,axes=plt.subplots(1,2,figsize=(10.2,3.3),gridspec_kw={'width_ratios':[1.15,1]},layout='constrained')
    ax=axes[0]
    ax.set_title('a   Ellipse orientation selection',loc='left')
    ax.axhline(1,color=GREY,ls=':',lw=.9)
    choices=[('raw',RUST,'Raw errors'),('width',AMBER,'Interval width'),('count',TEAL,'Counts only')]
    for key,col,name in choices:
        d=a[(a['sample']=='complement')&(a.template=='ELLIPTICITY')&(a.weight==key)]
        ax.step(d.phase_deg/2,d.fraction*24,where='mid',color=col,label=name,lw=1.6)
    ax.set(xlabel=r'Catalog ellipse angle modulo $180^\circ$',ylabel='Weighted density / uniform',
           xlim=(0,180),xticks=np.arange(0,181,30),ylim=(0,2.55))
    ax.legend(loc='upper right',fontsize=8)
    ax=axes[1]
    ax.set_title('b   Leakage of a fixed sky pattern',loc='left')
    keys=['SLOSH','ELLIPTICITY','M1','M2','M3','M4']
    for i,(key,col,name) in enumerate(choices):
        d=b[(b['sample']=='complement')&(b.weight==key)].set_index('template').loc[keys]
        ax.bar(np.arange(6)+(i-1)*.25, d.leakage*100,width=.235,color=col)
    ax.set(ylabel='Maximum leakage [%]',xticks=np.arange(6),xticklabels=['Slosh','Ellipse','M1','M2','M3','M4'],ylim=(0,29))
    ax.grid(axis='y',alpha=.18)
    save(fig,'angles')


if __name__=='__main__':
    stacks()
    harmonics()
    orientation()
