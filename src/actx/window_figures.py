"""The catalog window, coordinate audit and full-exclusion tests."""
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from .figures import INK,BLUE,TEAL,AMBER,GREY,RUST,SKY,RESULTS,DERIVED,save
from .two_center import flat
from .gated import evaluate


def boundary():
    with np.load(DERIVED/'wh_window.npz') as f:
        counts,u,v=np.histogram2d(f['q'],f['v'],bins=(105,70),range=((0,3),(0,2)))
    e=pd.read_csv(RESULTS/'window_cases.csv')
    t=e[e.conservative]
    c=pd.read_csv(RESULTS/'meridians.csv')
    fig=plt.figure(figsize=(10.4,6.5))
    g=fig.add_gridspec(2,2,height_ratios=[1.8,1],hspace=.52,wspace=.36)
    ax=fig.add_subplot(g[0,0])
    ax.set_title('a   Optical pair counts',loc='left',pad=10)
    im=ax.pcolormesh(u,v,counts.T,norm=LogNorm(vmin=1,vmax=counts.max()),cmap="viridis",rasterized=True)
    ax.plot([1.5,1.5,0],[0,1.5,1.5],lw=1.15,c=RUST)
    ax.text(.73,.83,'138 pairs\ninside smaller cut',ha='center',va='center',color=INK,fontsize=10,
            bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=3))
    ax.plot([0,1.48,1.48],[1.49,1.49,0],color=GREY,ls='--',lw=.8)
    ax.set(xlabel=r'Projected distance / larger $R_{500}$',ylabel=r'$|\Delta z|$ / photometric half-width')
    cb=fig.colorbar(im,ax=ax,pad=.03,aspect=32)
    cb.set_label('Pairs per bin',size=9)
    ax=fig.add_subplot(g[0,1])
    ax.set_title('b   Conservative exceptions',loc='left',pad=10)
    ax.axvline(.5,color=GREY,lw=1.,ls='--')
    ax.axhline(.5,color=GREY,lw=1.,ls='--')
    for tags,name,co,m in [(['wide_RA','wide_Dec'],'Wide coordinate gap',GREY,'o'),
                           (['RA_zero'],'Across 0° RA',RUST,'D'),(['tens_RA'],'Across other 10° boundaries',TEAL,'s')]:
        a=t[t.category.isin(tags)]
        ax.scatter(a.delta,a.ddec,color=co,s=19,alpha=.87,label=name,marker=m,linewidths=.45,edgecolors='white')
    ax.set(xscale='log',yscale='log',xlabel='Wrapped RA difference  [deg]',ylabel='Declination difference  [deg]')
    ax.legend(loc='lower left',fontsize=8,handlelength=1,borderaxespad=.2,frameon=True,edgecolor='none')
    ax=fig.add_subplot(g[1,:])
    b=c[(c['sample']=='fresh')&(c.phase==0)]
    ax.set_title('c   Compact pairs crossing integer meridians, at least one photometric redshift',loc='left',pad=8)
    ax.set_xlim(-6,360)
    ax.set_ylim(0,16)
    ax.set_xticks(np.arange(0,361,30))
    ax.set_xlabel('Right ascension  [deg]')
    ax.set_ylabel('Inside cut')
    ax.set_yticks([0,5,10,15])
    ax.bar(b.meridian,b.inside,width=2.8,color=RUST,zorder=3)
    ax.scatter(b.meridian[b.inside>0],b.inside[b.inside>0],c=RUST,marker='o',s=19,zorder=4,label='Inside cut')
    ax.text(7,14.4,'14 at 0°',color=RUST,weight='bold',fontsize=10)
    ax2=ax.twinx()
    ax2.spines['right'].set_visible(True)
    ax2.spines['right'].set_color(BLUE)
    ax2.tick_params(axis='y',colors=BLUE)
    ax2.set_ylabel('Control crossings',color=BLUE)
    ax2.set_ylim(0,145)
    ax2.plot(b.meridian,b.outer+b.redshift,color=BLUE,lw=1.05,alpha=.7,zorder=0)
    save(fig,'catalog_window')


def holes():
    fig=plt.figure(figsize=(10.5,6.9))
    gs=fig.add_gridspec(2,2,hspace=.42,wspace=.38,height_ratios=[1.08,1.])
    x,y=np.meshgrid(np.linspace(-1,1,401),np.linspace(-1,1,401))
    s=x*x+y*y
    a,b=.19,.27
    raw=flat(x,y,.5,1)
    new=evaluate(s,x,0.,a,b)
    hole=((s+.25+x)<a*a)|((s+.25-x)<b*b)
    for i,(title,K) in enumerate([('a   Direct exclusion',raw),('b   Compensated exclusion',new)]):
        ax=fig.add_subplot(gs[0,i])
        ax.set_title(title,loc='left',pad=8)
        v=np.ma.masked_where((s>1)|hole,K)
        im=ax.imshow(v,extent=(-1.0025,1.0025,-1.0025,1.0025),origin='lower',cmap=SKY,
                     vmin=-1,vmax=1,interpolation='none')
        for t,r in [(-.5,a),(.5,b)]:
            ax.add_patch(Circle((t,0),r,ec=GREY,fc='#edf0f3',lw=.8))
            ax.scatter(t,0,color=INK,marker='+',s=33,lw=1.1)
        ax.set(xticks=[-1,-.5,0,.5,1],yticks=[-.5,0,.5],xlim=(-1,1),ylim=(-.7,.7),
               xlabel=r'Along pair / $d$',ylabel=r'Perpendicular / $d$')
        ax.spines[['left','bottom']].set_visible(False)
        ax.tick_params(length=0)
    cb=fig.colorbar(im,cax=fig.add_axes([.898,.579,.011,.245]),ticks=[-1,-.5,0,.5,1])
    cb.set_label('Weight',labelpad=5)
    ax=fig.add_subplot(gs[1,0])
    ax.set_title('c   Optical third objects',loc='left',pad=9)
    d=pd.read_csv(RESULTS/'gated_field.csv')
    d=d[(~d.axis)&(d.eta_low==3)&(d.eta_high==6)&(d.order==1)]
    opts=[('eligible','nominal'),('cut_only','nominal'),('gated','nominal'),('gated','disjoint'),('gated','unrelated_spec')]
    ax.axvline(0,c=INK,lw=.8)
    for j,(name,tag) in enumerate(opts):
        r=d[(d.variant==name)&(d.test==tag)].iloc[0]
        ax.errorbar(r.difference*1000,j,xerr=r.se*1000,c=[INK,BLUE,TEAL,TEAL,GREY][j],fmt='o',capsize=3)
    ax.set(yticks=range(5),yticklabels=['Size-matched','Direct cut','Compensated','Disjoint pairs','Far in redshift'],
           ylim=(4.45,-.4),xlim=(-6,48),xlabel='Excess weighted count per 1,000 pairs')
    ax.grid(axis='x',alpha=.13)
    ax=fig.add_subplot(gs[1,1])
    ax.set_title('d   ACT pressure outside both disks',loc='left',pad=9)
    a=pd.read_csv(RESULTS/'outer_jack.csv')
    a=a[a.kernel=='primary']
    ax.axvline(0,c=GREY,lw=.9)
    for j,(name,co,m,lab) in enumerate([('observed',INK,'o','ACT'),('prediction',AMBER,'s','Model'),('residual',TEAL,'D','Residual')]):
        v=a[a.field==name]
        ax.errorbar(100*v.estimate,np.arange(3)+(j-1)*.19,xerr=100*v.se,fmt=m,color=co,label=lab,capsize=2.5,ms=5)
    ax.set(yticks=range(3),yticklabels=['Near − side','Near − far','Side − far'],ylim=(2.88,-.48),xlim=(-1.75,2.83),
           xlabel=r'Contrast  [$10^{-8}$ Compton $y$]')
    ax.legend(loc='lower center',ncol=3,handlelength=.7,columnspacing=1.,fontsize=8)
    ax.grid(axis='x',alpha=.12)
    save(fig,'catalog_holes')


if __name__=='__main__':
    boundary()
    holes()
