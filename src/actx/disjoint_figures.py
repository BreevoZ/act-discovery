"""Signed quartet scores, forecast and ACT measurements from fixed Z15 tables."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from .completeness_figures import read,lookup,styling,save,BLUE,RUST,GREY,TEAL
from .quartet_figures import TAGS,STYLES,MOVE,key
from .figures import INK


def point(ax,y,row,c,marker,scale=1.,fill=True):
    dx=student.ppf(.975,row.df)*row.se*scale
    ax.errorbar(row.value*scale,y,xerr=dx,c=c,fmt=marker,capsize=2,ms=5,
                mfc=c if fill else 'white',elinewidth=1.3,zorder=3)


def agreement():
    a=read('disjoint_values')
    n=read('disjoint_north_values')
    fig,(x,y)=plt.subplots(1,2,figsize=(10.9,5.15))
    fig.subplots_adjust(left=.127,right=.98,bottom=.18,top=.794,wspace=.40)
    key(fig)
    ticks=[4.5,3.,1.5,0.]
    for tag,(_,color,sym),dy in zip(TAGS,STYLES,MOVE):
        for i,(v,band) in enumerate([(a,'near'),(n,'near'),(a,'far'),(n,'far')]):
            u=lookup(v,tag=tag,band=band,variant='all',quantity='S')
            point(x,ticks[i]+dy,u,color,sym,100.,not i%2)
        for i,v in enumerate([a,n]):
            u=lookup(v,tag=tag,band='near_minus_far',variant='all',quantity='balance')
            point(y,3.+dy*1.55-3.*i,u,color,sym,fill=not i)
    styling(x,ticks,['Near    ACT','North','Far    ACT','North'],
            'Net sign agreement  [%]','a   Both redshift intervals')
    styling(y,[3.,0.],['ACT area','North'],
            'Change per 1,000 spectra','b   Signed counts, near minus far')
    y.set_ylim(-.97,3.97)
    y.axhspan(-.97,.97,color=BLUE,alpha=.06,lw=0)
    x.axhline(2.25,color=GREY,lw=.75,alpha=.5)
    y.axhline(1.5,color=GREY,lw=.75,alpha=.5)
    save(fig,'disjoint_agreement')


def outcomes():
    v=read('disjoint_values')
    sim=read('disjoint_simulation')
    fig,(a,g)=plt.subplots(1,2,figsize=(11.55,4.95))
    fig.subplots_adjust(left=.177,right=.984,bottom=.174,top=.79,wspace=.41)
    key(fig)
    tests=['unequal','one_exception','edge','unequal_R','unequal_gap','independent_pairs','shuffled_pairs']
    text=['Unequal scatter','One exception','Redshift edges','Spread cut','Mean gap cut','Two independent pairs','Pooled + shuffled']
    yy=np.arange(len(tests))[::-1]
    for j,(name,y) in enumerate(zip(tests,yy)):
        r=lookup(sim,model=name,band='near')
        color=[TEAL,TEAL,RUST,RUST,RUST,INK,TEAL][j]
        a.errorbar(100.*r.value,y,xerr=196.*r.mcse,fmt='o',c=color,ms=4.7,
                   lw=1.3,capsize=2)
        a.annotate(f'{100.*r.value:.1f}',(100.*r.value,y),xytext=(7,0),
                   textcoords='offset points',va='center',ha='left',fontsize=8.6,color=color)
    styling(a,yy,text,'Simulated net agreement  [%]','a   Same statistic, different populations')
    a.axhspan(1.51,4.49,color=RUST,alpha=.055,lw=0)
    a.set_xlim(-6.,118.)
    a.set_xticks([0.,25.,50.,75.,100.])
    tick=[3.,1.5,0.]
    for tag,(_,color,sym),dy in zip(TAGS,STYLES,MOVE):
        for y,field in zip(tick,['change_y','change_cib','change_triple']):
            u=lookup(v,tag=tag,band='near',variant='all',quantity=field)
            point(g,y+dy,u,color,sym,1000.)
    styling(g,tick,['Standard','CIB removed','Triple'],
            r'Agree minus disagree, Compton $y$  [$10^{-9}$]','b   ACT + Planck, 2.1′ apertures')
    g.axhspan(2.4,3.6,color=BLUE,alpha=.06,lw=0)
    save(fig,'disjoint_pressure')


if __name__=='__main__':
    agreement()
    outcomes()
