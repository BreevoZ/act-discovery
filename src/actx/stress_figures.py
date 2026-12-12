"""Plots of estimator failure modes, calibration and environmental cross-checks."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Wedge
from .figures import RESULTS,save,TEAL,BLUE,RUST,INK,GREY,AMBER


def read(name):
    return pd.read_csv(RESULTS/(name+'.csv'))


def gray(ax,at=0):
    ax.axvline(at,color=INK,alpha=.42,lw=.85)
    ax.grid(axis='x',lw=.7,alpha=.14)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)


def errors(ax,y,x,e,color,marker='o',filled=True,**kwargs):
    ax.errorbar(x,y,xerr=e,c=color,linestyle='none',marker=marker,ms=5,
                mfc=color if filled else 'white',capsize=2.5,lw=1.35,**kwargs)


def center():
    t=read('paired')
    order=['y_detect','y_opt','y_bcg','y_act','y4','cib','cib2','cib4','y_cubic']
    labels=['X-ray detection','Optical','Brightest galaxy','ACT detection','ACT DR6.02','CIB projected out',
            r'CIB + $\partial_\beta$ projected out','DR6.02 without CIB','Cubic interpolation']
    y=np.arange(len(order),0,-1)
    fig,axes=plt.subplots(1,3,figsize=(10.8,3.9),gridspec_kw=dict(wspace=.18))
    for i,(ax,key,title) in enumerate(zip(axes,['SLOSH','ELLIPTICITY','scalar'],
            [r'a   Dipole',r'b   Quadrupole',r'c   Centering statistic $S$'])):
        d=t[t.template==key].set_index('variant').loc[order]
        ax.set_title(title,loc='left',pad=9)
        ax.axhspan(5.5,9.5,color=BLUE,alpha=.048,lw=0)
        gray(ax)
        for j in range(len(y)):
            errors(ax,y[j],d.delta.iloc[j],d.delta_se.iloc[j],BLUE if j<4 else TEAL)
        ax.set_yticks(y,labels if not i else [])
        ax.set_ylim(.4,9.6)
        ax.set_xlabel((r'Change [$10^{-6}$ in $y$]' if i<2 else r'Change [$(10^{-6})^2$ in $y^2$]'))
    save(fig,'sensitivity')


def environment():
    fig=plt.figure(figsize=(10.8,5.65))
    grid=fig.add_gridspec(2,2,height_ratios=[1.2,1.85],hspace=.57,wspace=.73,width_ratios=[1,1.12])
    ax=fig.add_subplot(grid[0,:])
    ax.set_aspect('equal')
    for x,color,title in [(-4.3,TEAL,'Optical host'),(4.3,BLUE,'Reflected position')]:
        ax.add_patch(Wedge((x,0),.8,0,360,width=.5,facecolor=color,alpha=.28,lw=0))
        ax.add_patch(Wedge((x,0),1.6,0,360,width=.5,facecolor=color,alpha=.09,lw=0))
        ax.add_patch(Circle((x,0),1.6,edgecolor=color,lw=1.,facecolor='none'))
        ax.scatter(x,0,marker='+',s=35,color=color)
        ax.annotate('',(.28*np.sign(x),0),(x-.15*np.sign(x),0),arrowprops=dict(arrowstyle='->',color=INK,lw=1.1))
        ax.text(x,-1.89,title,ha='center',va='top',color=color,fontweight='bold')
        ax.text(x*0.42,.14,r'$d$',ha='center',fontsize=11)
    ax.scatter(0,0,marker='D',s=53,c=RUST)
    ax.text(0,.64,'Companion',color=RUST,ha='center',fontweight='bold')
    ax.text(0,-.83,r'$2.5 < d/R_{500} < 5$',ha='center')
    ax.set(xlim=(-6.2,6.2),ylim=(-2.32,1.8))
    ax.axis('off')
    ax=fig.add_subplot(grid[1,0])
    d=read('surroundings')
    keys=['excess','foreground','background','noshare','both_spec','window_0.01']
    labels=['Redshift excess','Foreground','Background','No repeated groups','Both spectroscopic','Narrow window']
    d=d[(d.field=='WH24')&(d.m==2)].set_index('variant').loc[keys]
    gray(ax)
    ax.set_title('a   Groups along the X-ray axis',loc='left',pad=8,fontsize=10.5)
    yy=np.arange(len(keys),0,-1)
    errors(ax,yy+.12,d['mean'],d.se,TEAL,label='Aligned')
    errors(ax,yy-.12,d.B,d.B_se,GREY,'s',False,label='Quadrature')
    ax.set(yticks=yy,yticklabels=labels,xlabel=r'Sum of $\cos 2\phi$ or $\sin 2\phi$ per host',ylim=(.44,6.55))
    ax.legend(loc='upper center',ncol=2,bbox_to_anchor=(.47,-.23),fontsize=9)
    ax=fig.add_subplot(grid[1,1])
    d=read('reflected')
    d=d[d.m==2].set_index(['key','variant'])
    d=d.loc[[('y','double'),('y','host'),('y','mirror'),('y','once'),('y4','double'),('cib4','double')]]
    labels=['Host minus reflection','Host alone','Reflection alone','One ordering','DR6.02','DR6.02 without CIB']
    gray(ax)
    ax.set_title('b   Inner pressure toward a companion',loc='left',pad=8,fontsize=10.5)
    errors(ax,yy+.12,d['mean'],d.se,BLUE,label='Aligned')
    errors(ax,yy-.12,d.cross,d.cross_se,GREY,'s',False,label='Quadrature')
    ax.set(yticks=yy,yticklabels=labels,xlabel=r'Quadrupole contrast per host [$10^{-6}$ in $y$]',ylim=(.44,6.55))
    ax.legend(loc='upper center',ncol=2,bbox_to_anchor=(.48,-.23),fontsize=9)
    save(fig,'environment')


def degeneracy():
    fig,axes=plt.subplots(1,2,figsize=(10.5,3.9),gridspec_kw=dict(wspace=.32))
    ax=axes[0]
    table=read('offset_predictions')
    base=table[(table.restricted)&(table.max_amp==3)&(table.max_shift==.45)]
    d=base[base.quantity.str.startswith('dip')]
    se=(d.prediction.values-d.observed.values)/d.z.values
    x=np.array([.1,.3,.5,.7,.95,1.3])
    ax.errorbar(x,d.observed,yerr=abs(se),c=INK,marker='o',ls='none',lw=1.4,capsize=3,label='Measured dipole')
    for limit,color,ls in [(.20,RUST,'--'),(.45,TEAL,'-')]:
        d=table[table.restricted&(table.max_amp==3)&(table.max_shift==limit)&table.quantity.str.startswith('dip')]
        ax.plot(x,d.prediction,ls=ls,color=color,label='Shift limit '+str(limit)+r' $R_{500}$')
    ax.set(xlabel=r'Radius / $R_{500}$',ylabel=r'X-ray aligned dipole [$10^{-6}$ in $y$]',ylim=(0,.65),xlim=(0,1.42))
    ax.grid(axis='y',alpha=.18)
    ax.set_title('a   Symmetric displaced profiles',loc='left',pad=9)
    ax.legend(loc='upper right',fontsize=8.5)
    ax=axes[1]
    t=read('closure')
    obs=t[t.variant=='corrected'].iloc[0]
    ax.axhspan(obs['mean']-obs.se,obs['mean']+obs.se,color=INK,alpha=.09,lw=0)
    ax.axhline(obs['mean'],c=INK,ls='--',lw=1.3,label='Measured ± 1 SE')
    u=read('closure_bounds')
    for scale,col,marker in [(2,BLUE,'^'),(3,TEAL,'o'),(4,RUST,'s')]:
        d=u[u.restricted&(u.max_amp==scale)]
        ax.plot(d.max_shift,d.pred_J,marker=marker,color=col,label='Amplitude limit ×'+str(scale))
    ax.set_title('b   Predicted phase closure',loc='left',pad=9)
    ax.set(xlabel=r'Allowed shift / $R_{500}$',ylabel='Closure in mock-response units',
           xticks=[.2,.45,.8],xlim=(.12,.88),ylim=(-.37,1.5))
    ax.axhline(0,ls=':',c=GREY,lw=.9)
    ax.legend(loc='lower left',bbox_to_anchor=(.01,-.39),ncol=2,fontsize=8.5)
    save(fig,'degeneracy')


def calibration():
    fig,axes=plt.subplots(1,2,figsize=(10.6,3.7),gridspec_kw=dict(wspace=.31))
    d=read('psf_mixture')
    ax=axes[0]
    r=np.linspace(0,125,500)
    for label,col,name in [('catalog',TEAL,'Isolated sources'),('bright',BLUE,'Bright subsample')]:
        g=d[d['sample']==label]
        curve=(1-np.exp(-.5*(r[:,None]/g.sigma_arcsec.values)**2))@g.fraction.values
        ax.plot(r,curve,color=col,label=name)
    ax.plot(r,1-np.exp(-.5*(r*2.35482/30.)**2),ls='--',color=RUST,label='30″ HEW Gaussian')
    ax.axvline(45,ls=':',c=GREY,lw=1.1)
    ax.text(47,.42,'45″ mask',color=GREY,fontsize=9)
    ax.set(ylabel='Fitted fraction inside radius',xlabel='Angular radius [arcsec]',xlim=(0,125),ylim=(0,1.04))
    ax.set_title('a   Effective X-ray blur',loc='left',pad=8)
    ax.legend(loc='lower right',fontsize=9)
    ax=axes[1]
    t=read('centering_mock')
    t=t[(t.center=='measured')&(t.selection=='count_weighted')&(t.ell==.2)&(t.injected==1.)]
    u=t[t.beam=='emp']
    g=t[t.beam=='gauss']
    y=np.arange(5,0,-1)
    gray(ax,1)
    labels=[f'{int(k)}′, {int(n)} photons' for k,n in zip(u.theta,u.expected)]
    errors(ax,y+.17,u.raw,0,GREY,'x',label='Same photon retained')
    errors(ax,y,g.alpha,g.mc_se,RUST,'s',False,label='Corrected, Gaussian')
    errors(ax,y-.17,u.alpha,u.mc_se,TEAL,'o',True,label='Corrected, measured PSF')
    ax.set(yticks=y,yticklabels=labels,xlabel='Recovered ratio for equal input shapes',xlim=(.28,1.22),ylim=(.38,5.6))
    ax.set_title('b   Photon noise and centering',loc='left',pad=8)
    ax.legend(loc='lower center',ncol=3,bbox_to_anchor=(-.20,-.42),fontsize=8.5,columnspacing=1.2)
    save(fig,'calibration')


if __name__=='__main__':
    center()
    environment()
    degeneracy()
    calibration()
