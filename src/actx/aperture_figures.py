"""Measured aperture scale, projected amplification, observed and simulated redistribution."""
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
from .figures import TEAL,BLUE,INK,GREY,RUST,AMBER,SKY,save
from .edge_figures import table
from .redistribution import change
from .redistribution_mock import population


def location():
    d=table('location_grid')
    f=table('location_slice')
    fig=plt.figure(figsize=(11,7.1))
    gs=fig.add_gridspec(2,2,hspace=.50,wspace=.37)
    ax=fig.add_subplot(gs[0,0])
    ax.set_title('a   Marked spectroscopic response',loc='left',pad=10)
    v=d[d.field=='primary_data'].pivot(index='b',columns='gamma',values='t')
    x=v.columns.to_numpy()
    y=np.exp(v.index.to_numpy())
    im=ax.pcolormesh(x,y,v.values,cmap=SKY,shading='nearest',norm=TwoSlopeNorm(0,-11,24),rasterized=True)
    for col,power,lab,dy in [(INK,1./3.,'Preprint',.046),(INK,2./3.,'Journal',-.086)]:
        yp=np.exp(-.4*power)
        ax.scatter(power,yp,facecolors='none',edgecolors=col,s=55,lw=1.,marker='o')
        ax.annotate(lab,xy=(power,yp),xytext=(power+.19,yp+dy),fontsize=9,
                    arrowprops=dict(arrowstyle='-',color=col,lw=.75,shrinkB=4),color=col)
    ax.set(xlabel=r'Exponent   $\gamma$',ylabel=r'Radius at $\ln E=0.4$  [Mpc]',xticks=[0,.33,.67,1,1.33])
    fig.colorbar(im,ax=ax,pad=.025,aspect=29,shrink=.95).set_label('Standard errors',fontsize=9)
    ax=fig.add_subplot(gs[0,1])
    ax.set_title('b   Seven redshift slices',loc='left',pad=10)
    for j in range(7):
        s=f[(f.scale=='published')&(f.window=='primary')&(f.group=='bin'+str(j))]
        r=s.x*np.exp(-s.mean_log_E*2./3.)
        c=plt.cm.viridis(.08+.78*j/6.)
        ax.plot(r,s.estimate*1000,lw=1.25,color=c)
        peak=np.argmax(s.t.values)
        ax.scatter(r.iloc[peak],s.estimate.iloc[peak]*1000,s=17,color=c,zorder=5)
    ax.text(.045,.905,r'$z=1.0$–$1.1$',transform=ax.transAxes,color=plt.cm.viridis(.77),fontsize=9,weight='bold')
    ax.text(.965,.905,r'$z=0.4$–$0.5$',transform=ax.transAxes,color=plt.cm.viridis(.08),fontsize=9,weight='bold',ha='right')
    ax.set(xlim=(.56,1.),ylim=(-16,29),xlabel='Trial radius at bin reference  [Mpc]',
           ylabel=r'Response  [$10^{-3}$ dex]')
    ax.axhline(0,c=INK,lw=.6)
    ax.grid(axis='y',alpha=.12)
    ax=fig.add_subplot(gs[1,0])
    ax.set_title('c   Radius relative to the published scale',loc='left',pad=10)
    ax.axvline(1,c=GREY,ls='--',lw=.9)
    ax.axhline(0,c=INK,lw=.8)
    for key,col,lab in [('remote',GREY,'Distant control'),('separated',TEAL,'Separated'),('primary',BLUE,'Broad')]:
        s=f[(f.scale=='published')&(f.window==key)&(f.group=='all')]
        ax.fill_between(s.x,1000*(s.estimate-s.se),1000*(s.estimate+s.se),color=col,lw=0,alpha=.15)
        ax.plot(s.x,s.estimate*1000,color=col,label=lab)
    ax.set(xlim=(.80,1.20),ylim=(-12.,24.),xlabel=r'Trial radius   [$E^{-2/3}$ Mpc]',ylabel=r'Response  [$10^{-3}$ dex]')
    ax.legend(fontsize=8,loc='upper left',ncol=1)
    ax.grid(axis='y',alpha=.13)
    ax=fig.add_subplot(gs[1,1])
    z=table('location_checks')
    ax.set_title('d   Fitted exponent and smoothing',loc='left',pad=10)
    for key,lab,co,m,dx in [('primary','Broad',BLUE,'o',-.0007),('separated','Separated',TEAL,'s',.0007)]:
        t=z[(z.variant=='power')&(z.window==key)]
        ax.errorbar(t.h+dx,t.gamma,t.gamma_se,label=lab,fmt=m+'-',color=co,ms=4,lw=1.3,capsize=2.5)
    ax.axhline(2./3.,ls='--',lw=1,color=GREY)
    ax.set(xlim=(.005,.086),ylim=(.59,.746),xlabel='Filter width in log distance',ylabel=r'Exponent   $\gamma$')
    ax.legend(loc='upper left',fontsize=8.5,ncol=2)
    ax.grid(axis='y',alpha=.14)
    save(fig,'stellar_radius')


def projected():
    f=table('projected_annuli')
    p=table('redistribution_curves')
    fig,axes=plt.subplots(1,2,figsize=(10.7,3.9),gridspec_kw={'wspace':.34})
    ax=axes[0]
    ax.set_title('a   Separated galaxies at the membership edge',loc='left',pad=10)
    ax.axvline(1,c=GREY,lw=1.,ls='--')
    ax.axhline(1,c=INK,lw=.85)
    for key,co,lab in [('separated',TEAL,r'$0.01\leq u<0.05$'),('wide',BLUE,r'$0.02\leq u<0.05$')]:
        d=f[(f.window==key)&(f.scheme=='base')]
        x=.5*(d.x0+d.x1)
        ax.fill_between(x,d.relative_lo,d.relative_hi,color=co,alpha=.12,lw=0,step='mid')
        ax.step(x,d.relative,where='mid',color=co,lw=1.55,label=lab)
    ax.set(xlim=(.45,2.55),ylim=(.75,1.53),xlabel=r'Separation   $R/r_{500}$',ylabel='Relative density')
    ax.legend(fontsize=9,loc='upper right')
    ax.grid(axis='y',alpha=.13)
    ax=axes[1]
    ax.set_title('b   Dependence on the reported radius',loc='left',pad=10)
    ax.axvline(1,c=GREY,lw=1.,ls='--')
    ax.axhline(1,c=INK,lw=.85)
    for group,co,lab in [('low_a',RUST,r'$a<0.62$'),('mid_a',TEAL,r'$0.62\leq a<0.75$'),('high_a',BLUE,r'$a\geq 0.75$')]:
        d=p[(p.axis=='first')&(p.group==group)]
        ax.fill_between(d.x,d.relative_lo,d.relative_hi,color=co,alpha=.12,lw=0)
        ax.plot(d.x,d.relative,color=co,lw=1.3,label=lab)
    ax.set(xlim=(.62,1.44),ylim=(.35,2.1),xlabel=r'Separation   $R/r_1$',ylabel='Relative density')
    ax.legend(loc='upper right',ncol=1,fontsize=8.5)
    ax.grid(axis='y',alpha=.13)
    save(fig,'stellar_projected')


def effect():
    fig=plt.figure(figsize=(10.9,7.))
    gs=fig.add_gridspec(2,2,wspace=.37,hspace=.51)
    ax=fig.add_subplot(gs[0,0])
    ax.set_title('a   A tracer changes its own scaled position',loc='left',pad=9)
    q=np.linspace(.35,1.52,501)
    a0=.61
    a1=.659
    ax.plot(q,q/a0,color=GREY,ls='--',label='Fixed radius')
    k=q<1.
    ax.plot(q[k],q[k]/a1,c=RUST,label='Larger radius inside')
    ax.plot(q[~k],q[~k]/a0,c=RUST)
    ax.axvline(1.,color=GREY,lw=.7)
    ax.axhspan(1./a1,1./a0,color=AMBER,alpha=.20,lw=0)
    ax.text(.40,1.62,'Gap',color=RUST,fontsize=9)
    ax.scatter([1.,1.],[1./a0,1./a1],s=20,color=RUST,zorder=3)
    ax.set(xlabel=r'Initial aperture coordinate   $q=R/r_1$',ylabel=r'$x=R/r_{500}$',xlim=(.35,1.5),ylim=(.45,2.55))
    ax.legend(loc='upper left',fontsize=8.5)
    ax=fig.add_subplot(gs[0,1])
    ax.set_title('b   Simulated uniform tracer field',loc='left',pad=9)
    w,a,b=population('stable',order=768)
    r=np.arange(.90,2.31,.01)
    rings=np.column_stack([r,r+.01])
    pred=w@(change(b,rings)-change(a,rings))
    ax.axhline(1.,c=GREY,ls='--',lw=1.15,label='Fixed radius')
    ax.plot(r+.005,1.+pred/(w@a**2),color=RUST,label='Changing radius')
    ax.fill_between(r+.005,1.,1.+pred/(w@a**2),color=RUST,alpha=.11,lw=0)
    ax.set(xlabel=r'Scaled separation   $x$',ylabel='Density / fixed-radius value',xlim=(.92,2.30),ylim=(.83,1.2))
    ax.legend(loc='upper right',fontsize=8.5)
    ax.grid(axis='y',alpha=.12)
    ax=fig.add_subplot(gs[1,0])
    d=table('redistribution_bins')
    s=d[(d.group=='base')&(d.window=='separated')&(d.n>=1000)]
    ax.set_title('c   Observed jump at the initial aperture',loc='left',pad=9)
    ax.axhline(0,c=INK,lw=.8)
    for idx,u in enumerate([s.step.values<0,s.step.values>=0]):
        ax.errorbar(s.a[u],s.step[u],s.step_se[u],fmt='o',color=[RUST,TEAL][idx],lw=1.35,ms=4,capsize=2.)
    ax.set(xlabel=r'Radius ratio   $a=r_{500}/r_1$',ylabel=r'Jump per center per unit $q$',xlim=(.45,.92))
    ax.grid(axis='y',alpha=.14)
    ax=fig.add_subplot(gs[1,1])
    ax.set_title('d   Separated galaxies outside membership',loc='left',pad=9)
    d=table('redistribution_curves')
    s=d[(d.group=='base')&(d.axis=='scaled')&(d.lo>=1.2)]
    for l,h,co in [(1.20,1.35,BLUE),(1.4,1.7,AMBER),(1.9,2.1,BLUE)]:
        ax.axvspan(l,h,color=co,alpha=.08,lw=0)
    ax.errorbar(s.x,s.data,yerr=s.data_se,fmt='o',c=INK,ms=3,lw=1.0,label='Measured')
    ax.axhline(.21,color=GREY,lw=.8,ls='--')
    y=.21+s.model_data
    ax.plot(s.x,y,c=RUST,lw=1.55,label='Model + constant')
    ax.fill_between(s.x,y-s.model_data_se,y+s.model_data_se,color=RUST,alpha=.11,lw=0)
    ax.set(xlim=(1.18,2.52),ylim=(.17,.259),xlabel=r'Scaled separation   $x$',ylabel=r'LRGs per center per $x\,dx$')
    ax.grid(axis='y',alpha=.12)
    ax.legend(loc='upper right',fontsize=8.5)
    save(fig,'stellar_redistribution')


if __name__=='__main__':
    location()
    projected()
    effect()
