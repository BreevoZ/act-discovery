"""Z16. Projection comparisons, controls and ACT pressure, read from archived tables."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
import matplotlib.pyplot as plt
from .completeness_figures import read,lookup,styling,save,BLUE,RUST,TEAL,GREY,INK,legend


def main_table():
    a=read('local_pair_values').assign(tag='high',place='act')
    b=read('pair_transfer_values')
    data=pd.concat([a,b],ignore_index=True)
    return data[(data.partition=='main')&(data.reference=='survey')&(data.kind=='local')]


def plot(ax,r,y,c,mark,scale=100.):
    s=student.ppf(.975,r.df)*r.se
    ax.errorbar(scale*r.value,y,xerr=scale*s,color=c,fmt=mark,capsize=2,ms=5,lw=1.35,zorder=3)


def scores():
    data=main_table()
    fig,axes=plt.subplots(1,2,figsize=(11.,5.4),sharey=True)
    fig.subplots_adjust(left=.205,right=.985,bottom=.17,top=.795,wspace=.095)
    labels=['High LRG   ·   ACT','High LRG   ·   North','Low LRG    ·   ACT','Low LRG    ·   North']
    ticks=[4.6,3.2,1.4,0.]
    cases=[('high','act'),('high','north'),('low','act'),('low','north')]
    styles=[('Measured',BLUE,'o'),('Two-pair prediction',TEAL,'s'),('Residual',RUST,'D')]
    legend(fig,styles,.995)
    for ax,band,title in zip(axes,['near','far'],['a   750–2,500 km/s','b   4,500–6,250 km/s']):
        for y,(tag,place) in zip(ticks,cases):
            for dy,field,(_,c,sym) in zip([.275,0.,-.275],['sign','pred_sign','res_sign'],styles):
                v=lookup(data,tag=tag,place=place,band=band,quantity=field)
                plot(ax,v,y+dy,c,sym)
        styling(ax,ticks,labels,'Centered score per 100 terms',title)
        ax.axhspan(-.65,2.30,color=GREY,alpha=.06,lw=0)
        ax.set_xlim(-5.,15.)
        ax.set_xticks([-4,0,4,8,12])
    save(fig,'pair_projection_scores')


def calibration():
    m=read('local_pair_simulation')
    b=main_table()
    styles=[('Pooled pairs',INK,'o'),('Local pairs',TEAL,'D')]
    fig,(a,h)=plt.subplots(1,2,figsize=(11.35,5.4))
    fig.subplots_adjust(left=.176,right=.987,bottom=.17,top=.815,wspace=.48)
    ticks=np.arange(6)[::-1]
    for y,model in zip(ticks,['independent','doublets','triplets','mixture','detection','four']):
        for dy,ref,(_,c,s) in zip([.155,-.155],['global','local'],styles):
            r=lookup(m,model=model,quantity='res_sign',reference=ref)
            a.errorbar(100.*r['mean'],y+dy,xerr=196.*r.mcse,fmt=s,c=c,ms=4.8,lw=1.2,capsize=2)
    a.axhspan(1.54,2.46,color=RUST,alpha=.075,lw=0)
    styling(a,ticks,['Independent','Doublets','Triplets','Varying pair fraction','Varying detection','Injected quartets'],
            'Mean sign residual × 100','a   Simulations')
    a.set_xlim(-.85,5.4)
    cases=[('high','near'),('high','far'),('low','near'),('low','far')]
    yt=[4.6,3.25,1.35,0.]
    for y,(tag,band) in zip(yt,cases):
        for delta,name,c,s in [(.19,'pressure',BLUE,'s'),(-.19,'res_pressure',RUST,'o')]:
            row=lookup(b,place='act',tag=tag,band=band,quantity=name)
            plot(h,row,y+delta,c,s,1.e3)
    styling(h,yt,['High   ·   Near','High   ·   Far','Low    ·   Near','Low    ·   Far'],
            r'Marked score  [$10^{-9}$ in Compton $y$]','b   ACT + Planck, 2.1′')
    h.axhline(2.3,color=GREY,lw=.7,alpha=.5)
    h.set_xlim(-28.,45.)
    for ax,z in [(a,styles),(h,[('Measured',BLUE,'s'),('Residual',RUST,'o')])]:
        h0=[plt.Line2D([],[],color=c,ls='none',marker=s,ms=5,label=name) for name,c,s in z]
        ax.legend(handles=h0,ncol=2,loc='lower center',bbox_to_anchor=(.5,1.114),columnspacing=1.6,
                  handletextpad=.25,borderaxespad=0.)
    save(fig,'pair_projection_calibration')


def leverage():
    h=read('north_leverage_depth')
    a=read('regional_leverage')
    a=a[(a.place=='north')&(a.tag=='high')&(a.band=='near')&(a.quantity=='res_sign')]
    d=h.merge(a,on='block',validate='one_to_one')
    v=read('north_leverage_cuts')
    fig,(x,y)=plt.subplots(1,2,figsize=(11.5,5.15))
    fig.subplots_adjust(left=.085,right=.99,top=.79,bottom=.173,wspace=.57)
    for flag,tag,c in [(False,'Other cells',BLUE),(True,'Three most exposed',RUST)]:
        k=d[d.trio==flag]
        x.scatter(k.multi*100.,k.null_score*100.,s=12.+3100.*k.weight,alpha=.72,
                  edgecolors='white',linewidths=.6,color=c,label=tag)
    x.set_title('a   High-redshift LRGs in the north',loc='left',pad=10)
    x.set_ylabel('Contribution to score × 100',labelpad=6)
    x.set_xlabel('Spectra with ≥3 tiles  [%]',labelpad=7)
    x.set_xlim(-3.,92.)
    x.axhline(0.,color=GREY,lw=1.,ls='--',zorder=-1)
    x.grid(axis='y',alpha=.14)
    x.set_ylim(min(-.36,100.*d.null_score.min()-.08),.74)
    choices=['all','outside_three','outside_strip','outside_deep','deep_only','cap90','density']
    yi=np.arange(len(choices))[::-1]
    for y0,sample in zip(yi,choices):
        row=lookup(v,sample=sample,band='near')
        for dy,pre,c,s in [(.15,'t',INK,'s'),(-.15,'sign',TEAL,'o')]:
            q=row.estimate
            limits=100.*np.array([[q-row[pre+'_low']],[row[pre+'_high']-q]])
            y.errorbar(100.*q,y0+dy,xerr=limits,fmt=s,c=c,capsize=2,lw=1.2,ms=4.6)
    styling(y,yi,['All','Remove three','Remove 30°–36°','Remove deep','Deep only','Cap exposure','Density weights'],
            'Near sign residual × 100','b   Refitted projection')
    y.axhspan(5.52,6.48,color=BLUE,alpha=.06,lw=0)
    for ax,z in [(x,[('Other cells',BLUE,'o'),('Three most exposed',RUST,'o')]),
                 (y,[('Regional t',INK,'s'),('Sign inversion',TEAL,'o')])]:
        key=[plt.Line2D([],[],color=c,ls='none',marker=s,ms=5.5,label=name) for name,c,s in z]
        ax.legend(handles=key,ncol=2,loc='lower center',bbox_to_anchor=(.5,1.124),
                  columnspacing=1.5,handletextpad=.25,borderaxespad=0.)
    save(fig,'pair_projection_leverage')


if __name__=='__main__':
    scores()
    calibration()
    leverage()
