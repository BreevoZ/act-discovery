"""Summaries of the quartet measurements. Uses only committed numerical outputs."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from scipy.stats import t as student
from .completeness_figures import read,lookup,styling,whisker,save,BLUE,RUST,GREY,TEAL
from .figures import INK
from .coherence_figures import KEY
from .rank_figures import cross

TAGS=['cmass','low','high','elg']
LABELS=['BOSS CMASS','DESI LRG   0.40–0.70','DESI LRG   0.75–1.10','DESI ELG   0.80–1.60']
STYLES=KEY+[('ELG','#764979','^')]
MOVE=[.39,.13,-.13,-.39]


def key(fig,top=1.01):
    h=[Line2D([],[],color=c,ls='none',marker=m,ms=5.5,label=name)
       for name,(_,c,m) in zip(LABELS,STYLES)]
    fig.legend(handles=h,ncol=4,loc='upper center',bbox_to_anchor=(.51,top),
               handletextpad=.22,columnspacing=1.65)


def join(name):
    return pd.concat([read('exception_'+name),read('elg_quartet_'+name).assign(tag='elg')],
                     ignore_index=True)


def contours():
    psi=np.linspace(0.,np.pi/4.,300)
    y=(psi-np.arcsin(np.sin(psi)/np.sqrt(2.)))*12./np.pi
    x=np.linspace(0.,1.,300)
    lim=np.cos(psi)/np.sqrt(1.+np.cos(psi)**2)
    a=1.-x[None,:]*(1.-lim[:,None])
    t=np.sqrt(1.-a*a)
    s=(a+t*(np.cos(psi)+np.sin(psi))[:,None])/np.sqrt(3.)
    return x,y,a,s


def directions():
    data=join('directions')
    fig,axes=plt.subplots(2,4,figsize=(11.4,6.15),sharex=True,sharey=True)
    fig.subplots_adjust(left=.104,right=.91,top=.898,bottom=.177,wspace=.125,hspace=.13)
    x,y,a,s=contours()
    for r,(band,tagline) in enumerate([('main','All quartets'),('r3','Large spread')]):
        for j,(tag,label) in enumerate(zip(TAGS,LABELS)):
            ax=axes[r,j]
            sel=data[(data.place=='pooled')&(data.tag==tag)&(data.variant==band)]
            u=sel.pivot(index='az',columns='height',values='ratio').values
            if u.shape!=(9,9) or not np.isclose(np.mean(u),1.):
                raise ValueError('shape frequencies')
            im=ax.imshow(u,norm=LogNorm(vmin=1./8.,vmax=8.),extent=[0.,1.,0.,1.],
                         origin='lower',interpolation='nearest',cmap='RdBu_r')
            for z,style in [(a,'solid'),(s,'dashed')]:
                ax.contour(x,y,z,levels=[np.cos(np.deg2rad(25.))],colors=INK,linewidths=1.1,
                           linestyles=style)
            if r==0:
                ax.set_title(label,pad=8,fontsize=10.)
            ax.set_xticks([0.,.5,1.],['0','0.5','1'])
            ax.set_yticks([0.,.5,1.],['0','0.5','1'])
            ax.tick_params(length=2,pad=4)
            if not j:
                ax.set_ylabel(tagline,labelpad=12,fontweight='bold',fontsize=10.)
    fig.text(.005,.53,'Normalized azimuth',ha='left',va='center',rotation=90,fontsize=11.)
    fig.text(.51,.081,'Normalized distance from a two-pair configuration',ha='center',fontsize=11.)
    cb=fig.colorbar(im,cax=fig.add_axes([.93,.229,.014,.61]),extend='min',
                    ticks=[.125,.25,.5,1.,2.,4.,8.])
    cb.ax.set_yticklabels(['⅛','¼','½','1','2','4','8'])
    cb.ax.minorticks_off()
    cb.set_label('Observed / Gaussian',labelpad=7)
    h=[Line2D([],[],color=INK,ls=k,lw=1.2,label=name)
       for k,name in [('solid','Two pairs, left of curve'),('dashed','Triple with outlier, right of curve')]]
    fig.legend(handles=h,ncol=2,loc='lower center',bbox_to_anchor=(.51,-.005))
    save(fig,'quartet_directions')


def bounds():
    a=read('bound_values')
    c=read('bound_coverage')
    fig,axes=plt.subplots(1,2,figsize=(10.7,4.8),sharey=True)
    fig.subplots_adjust(left=.08,right=.98,top=.80,bottom=.2,wspace=.10)
    h=[]
    for ax,(band,title) in zip(axes,[('main','a   All spreads'),('r3','b   Spread of 1,500–2,500 km/s')]):
        for tag,(label,color,sym),dx in zip(TAGS,KEY,[-.115,0,.115]):
            names=['B','cap10','cap15','cap20','cap25']
            u=[lookup(a,place='north',variant=band,tag=tag,quantity=name) for name in names]
            low=[lookup(c,place='north',variant=band,tag=tag,quantity=name) for name in names]
            value=np.array([v.value for v in u])
            x=np.arange(len(u))+dx
            artist=ax.errorbar(x,value,yerr=np.array([value-[v.registered for v in low],
                       np.zeros(len(low))]),fmt=sym,color=color,ms=5,label=label,capsize=3,lw=1.25)
            ax.plot(x,[v.wide for v in low],marker='_',ms=8,ls='none',color=color)
            if ax==axes[0]:
                h.append(artist)
        ax.axvspan(-.5,.5,color=GREY,alpha=.075,lw=0)
        ax.set_xticks(np.arange(5),['Moment','10°','15°','20°','25°'])
        ax.set_xlabel('Bound used on northern sky',labelpad=6)
        ax.set_xlim(-.45,4.45)
        ax.set_ylim(.0,.70)
        ax.grid(axis='y',alpha=.21)
        ax.set_title(title,loc='left',pad=10)
    axes[0].set_ylabel('Weight outside the uniform model')
    h.append(Line2D([],[],ls='none',marker='_',ms=9,color=INK,label='Widest error check'))
    fig.legend(handles=h,ncol=4,loc='upper center',bbox_to_anchor=(.52,1.005))
    save(fig,'quartet_bounds')


def alignment():
    data=join('values')
    data=data[data.place=='pooled']
    fig,(a,g)=plt.subplots(1,2,figsize=(11.2,4.9))
    fig.subplots_adjust(left=.119,right=.985,bottom=.17,top=.8,wspace=.4)
    key(fig)
    ticks=[4.5,3.,1.5,0.]
    pats=['pair15','pair20','pair25','triple25']
    bands=['main','r1','r2','r3']
    for tag,(_,color,sym),dy in zip(TAGS,STYLES,MOVE):
        for y,pat,band in zip(ticks,pats,bands):
            r=lookup(data,tag=tag,pattern=pat,variant='main',quantity='C')
            p=100.*(2.*r.value+1.)/3.
            se=100.*2./3.*r.se*student.ppf(.975,r.df)
            a.errorbar(p,y+dy,xerr=se,fmt=sym,color=color,ms=4.6,capsize=2,lw=1.2)
            t=lookup(data,tag=tag,pattern='all',variant=band,quantity='T')
            whisker(g,y+dy,t,color,sym)
    a.axvline(100./3,color=GREY,lw=1.2,ls='--',zorder=-1)
    a.set_xlim(29.,53.)
    a.set_xticks([30,35,40,45,50])
    a.set_yticks(ticks,['Pair   15°','Pair   20°','Pair   25°','Triple   25°'])
    a.set_ylim(-.67,5.17)
    a.spines['left'].set_visible(False)
    a.tick_params(axis='y',length=0,pad=6)
    a.grid(axis='x',alpha=.13)
    a.set_title('a   Closest pairs on the sky',loc='left',pad=11)
    a.set_xlabel('Agreement with redshift split  [%]',labelpad=7)
    styling(g,ticks,['All','0–1,000','1,000–1,500','1,500–2,500'],
            'Mean shape score  $T$','b   Redshift spread  [km/s]')
    g.set_xlim(-.024,.058)
    a.axhspan(.92,2.08,color=BLUE,alpha=.06,lw=0)
    g.axhspan(3.92,5.08,color=BLUE,alpha=.06,lw=0)
    save(fig,'quartet_alignment')


def response():
    e=join('response')
    v=pd.concat([e[(e.variant=='main')|(e.tag=='elg')],read('bound_response').query(
       "variant=='main' and mark=='B'")],ignore_index=True)
    fig,(a,g)=plt.subplots(1,2,figsize=(10.8,4.6),sharey=True)
    fig.subplots_adjust(left=.182,right=.99,bottom=.18,top=.77,wspace=.12)
    key(fig)
    ticks=[3.,1.5,0.]
    labels=['Mixture score  $B$','Shape score  $T$','Pair agreement  $C$']
    for ax,field,title,xlabel,scale in [(a,'y4_4.5','a   ACT + Planck, 4.5′',
              r'Compton $y$ per unit score  [$10^{-6}$]',1.),
              (g,'act','b   ACT cluster within 3′','Incidence per unit score  [percentage points]',100.)]:
        for tag,(_,color,sym),dy in zip(TAGS,STYLES,MOVE):
            for y,mark in zip(ticks,['B','T','C']):
                row=lookup(v,quantity=field,tag=tag,mark=mark)
                whisker(ax,y+dy,row,color,sym,scale)
        styling(ax,ticks,labels,xlabel,title)
    save(fig,'quartet_response')


if __name__=='__main__':
    directions()
    bounds()
    alignment()
    response()
