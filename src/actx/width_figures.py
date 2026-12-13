"""Pressure and catalog incidence at fixed multiplicity. Data from Z12a–c."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from .completeness_figures import read,lookup,styling,legend,whisker,save,BLUE,RUST,GREY,TEAL
from .rank_figures import cross
from .coherence_figures import KEY

TAGS=['cmass','low','high']


def pressure():
    d=read('width_values')
    fig,(a,b)=plt.subplots(1,2,figsize=(11.1,5.1))
    fig.subplots_adjust(left=.08,right=.984,top=.81,bottom=.15,wspace=.66)
    legend(fig,KEY,top=1.)
    cross(a,False)
    ticks=[7.5,6.,4.5,3.,1.5,0.]
    tests=[('main','y4_2.1'),('main','cib4_2.1'),('main','triple_2.1'),
           ('strict','y4_2.1'),('outside','y4_2.1'),('far','y4_2.1')]
    r=np.array([1.5,2.1,3.,4.5,6.])
    for tag,(_,color,sym),dy in zip(TAGS,KEY,[.34,0.,-.34]):
        def get(label,field):
            return lookup(d,tag=tag,variant=label,quantity=field)
        y=[get('main',f'y4_{t:g}') for t in r]
        p=[1000.*v.value for v in y]
        s=[1000.*v.se*student.ppf(.975,v.df) for v in y]
        a.errorbar(r-dy*.29,p,yerr=s,color=color,marker=sym,capsize=2,ms=5,lw=1.25)
        for y,(label,field) in zip(ticks,tests):
            whisker(b,y+dy,get(label,field),color,sym,1000.)
    a.set_xticks(r)
    a.set_title('a   Compensated apertures',loc='left',pad=11)
    a.set_ylabel(r'Compton $y$ per exchange  [$10^{-9}$]')
    a.set_xlabel('Disk radius  [arcmin]',labelpad=7)
    a.set_xlim(1.15,6.35)
    a.set_ylim(-32,100)
    labels=['Baseline','CIB removed','Triple constraint','9.5′ clearance','Away from clusters','Distant window']
    styling(b,ticks,labels,r'Compton $y$ per exchange  [$10^{-9}$]','b   Tests at 2.1 arcmin')
    b.set_xlim(-69,101)
    b.axhline(.75,color=GREY,lw=.8,alpha=.4)
    b.axhspan(6.94,8.06,color=BLUE,alpha=.055,lw=0)
    save(fig,'width_pressure')


def catalogs():
    d=read('width_xray_values')
    fig,(a,b)=plt.subplots(1,2,figsize=(11.2,4.35))
    fig.subplots_adjust(left=.14,right=.984,top=.78,bottom=.18,wspace=.67)
    legend(fig,KEY,top=1.)
    for ax,panel in [(a,'north'),(b,'original')]:
        if panel=='north':
            tests=[('north','main','any3'),('north','main','shifted'),('north','far','any3')]
            labels=['eRASS1','Shifted sky','Distant window']
            title='a   Northern test area'
            ax.set_xlim(-.67,.68)
        else:
            tests=[('act','main','any3'),('act','main','best'),('overlap','main','any3')]
            labels=['ACT','ACT, redshift cut','eRASS1, west']
            title='b   Original ACT area'
            ax.set_xlim(-.2,1.65)
        ticks=[3.2,1.6,0.]
        for tag,(_,color,sym),dy in zip(TAGS,KEY,[.34,0.,-.34]):
            for y,(place,variant,field) in zip(ticks,tests):
                v=lookup(d,tag=tag,place=place,variant=variant,quantity=field)
                whisker(ax,y+dy,v,color,sym,100.)
        styling(ax,ticks,labels,'Change in incidence  [percentage points]',title)
    a.axhspan(2.64,3.76,color=BLUE,alpha=.055,lw=0)
    save(fig,'width_catalogs')


def union():
    d=read('width_union_values').query("place=='act' and variant=='main'")
    fig,(a,b)=plt.subplots(1,2,figsize=(10.6,4.5),sharey=True)
    fig.subplots_adjust(left=.185,right=.984,top=.8,bottom=.17,wspace=.16)
    legend(fig,[('CMASS centers',BLUE,'o'),('DESI centers',RUST,'s')],top=.99)
    ticks=[3.6,2.4,1.2,0.]
    labels=['Original counts','+ Projected count','+ Close count','+ Both counts']
    for ax,field,scale,title,xlabel in [
        (a,'act',100.,'a   Near an ACT cluster','Incidence change  [percentage points]'),
        (b,'y4',1000.,'b   Aperture at 2.1 arcmin',r'Compton $y$ per exchange  [$10^{-9}$]')]:
        for tag,(_,color,sym),dy in zip(TAGS,KEY,[.17,-.17]):
            for y,level in zip(ticks,['original','projected','close','both']):
                v=lookup(d,tag=tag,level=level,quantity=field)
                whisker(ax,y+dy,v,color,sym,scale)
        styling(ax,ticks,labels,xlabel,title)
        ax.axhspan(.73,1.67,color=BLUE,alpha=.055,lw=0)
    a.set_xlim(-.06,1.58)
    b.set_xlim(-20,110)
    save(fig,'width_union')


if __name__=='__main__':
    pressure()
    catalogs()
    union()
