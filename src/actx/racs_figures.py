"""Z80–81. RACS-centered comparisons and transfer to reserved positions."""
import numpy as np
import pandas as pd
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .radio_scatter_figures import intervals,style
from .microwave_center_figures import canvas

GROUPS=[('S1','S1 · SUMSS',TEAL,'o'),('S2','S2 · SUMSS',RUST,'s'),
        ('S3','S3 · SUMSS',BLUE,'D'),('N','N · NVSS',GREY,'o'),('N2','N2 · NVSS',GREY,'D')]


def both(tab):
    return pd.concat([read('racs_'+k+'_'+tab) for k in ['compare','transfer']],ignore_index=True)


def partial(ax,points,main,name,scale,title,ylabel):
    ax.axvline(0.,c=GREY,lw=.8,alpha=.65)
    ax.axhline(0.,c=GREY,lw=.8,alpha=.65)
    for key,label,c,mk in GROUPS[:3]:
        rows=points[(points['sample']==key)&(points.term==name)].sort_values('x')
        fit=lookup(main,sample=key,term=name,case='main')
        if len(rows)!=10:
            raise ValueError('partial bins')
        x=np.linspace(-.665,.665)
        ax.plot(x,x*fit.value*scale,c=c,lw=1.35)
        ax.errorbar(rows.x,scale*rows.value,yerr=scale*rows.se,c=c,fmt=mk,ms=4.,
               capsize=1.8,lw=1.15,label=key)
    ax.set(xlabel='Residual Q   [deg²]',ylabel=ylabel)
    ax.set_title(title,loc='left',pad=10)


def comparison(ax,t,name,scale,margin,title,xlabel):
    ax.axvline(0.,lw=.8,c=GREY)
    ax.axhline(1.5,lw=.6,c=GREY,alpha=.64)
    ax.fill_betweenx([-.48,1.5],-margin*scale,margin*scale,fc=GREY,alpha=.15)
    for j,(key,label,c,mk) in enumerate(GROUPS):
        r=lookup(t,sample=key,case='main',term=name)
        if r.primary!=1:
            raise ValueError('primary')
        intervals(ax,r,c,4-j,scale,mk)
    style(ax,[label for _,label,_,_ in GROUPS],title,xlabel)


def compare():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.145,right=.975,hspace=.6,wspace=.55)
    points=both('bins')
    main=both('main')
    partial(a,points,main,'ln_ratio',100.,'a   SUMSS relative to RACS',
               'Residual log flux ratio   [×100]')
    partial(b,points,main,'west',1.,'b   Position relative to RACS','Residual west offset   [arcsec]')
    a.legend(loc='upper right',fontsize=8.6,ncol=3,columnspacing=.64,handlelength=1.2)
    comparison(c,main,'ln_ratio',100.,.02,'c   Flux slopes and controls','100 × log flux ratio / deg²')
    comparison(d,main,'west',1.,.15,'d   West slopes and controls','West offset   [arcsec / deg²]')
    save(fig,'racs_compare')


def rows(ax,t,name,scale,title,ylabel):
    ax.axhline(0.,lw=.8,c=GREY)
    for x in [-48.,-40.]:
        ax.axvline(x,c=GREY,lw=.85,ls='--')
    for key,label,col,mk in GROUPS[:3]:
        z=t[(t['sample']==key)&(t['group']=='dec')&(t['case']=='only')&(t.term==name)]
        if len(z)==0:
            raise ValueError('missing latitude')
        ax.errorbar(z.label+.5,scale*z.value,yerr=scale*z.se,fmt=mk,color=col,lw=1.12,
                    ms=4.4,capsize=2.,label=key)
    ax.set(xlim=(-55.,-30.),xticks=[-55,-50,-45,-40,-35,-30],
        xlabel='RACS declination   [deg]',ylabel=ylabel)
    ax.set_title(title,loc='left',pad=10)


def transfer(ax,t,metric,title):
    ax.axvline(0.,lw=.85,c=GREY)
    ax.axhline(1.5,lw=.55,c=GREY,alpha=.58)
    z=t[(t['mode']=='paired')&(t.term==metric)&(t.summary=='fraction')]
    labels=[]
    for j,(test,train) in enumerate([('S3','S2'),('S3','S1'),('N2','S2'),('N2','S1')]):
        a=z[(z['sample']==test)&(z.train==train)]
        if len(a)!=7:
            raise ValueError('widths')
        n=a.iloc[0].copy()
        n.low=a.low.min()
        n.high=a.high.max()
        col,mark=(RUST,'s') if train=='S2' else (TEAL,'o')
        intervals(ax,n,col,3-j,100.,mark)
        labels.append(train+' → '+test)
    style(ax,labels,title,'Reduction in mean squared error   [%]')


def validation():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.14,right=.974,hspace=.59,wspace=.52)
    t=both('rows')
    rows(a,t,'ln_ratio',100.,'a   Flux by declination','100 × log flux ratio / deg²')
    rows(b,t,'west',1.,'b   Position by declination','West offset   [arcsec / deg²]')
    a.margins(y=.16)
    a.legend(loc='lower left',ncol=3,columnspacing=.65,handlelength=1.45,fontsize=8.5)
    z=read('racs_transfer_risk')
    transfer(c,z,'ln_ratio','c   Transferring the flux slope')
    transfer(d,z,'west','d   Transferring the position slope')
    save(fig,'racs_transfer')


if __name__=='__main__':
    compare()
    validation()
