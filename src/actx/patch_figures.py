"""Z22. Changes in angular tolerance and temperature support."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY,lookup,legend
from .rank_figures import cross
from .shell_figures import point,rows

POOLS=[('original','Full LRG',BLUE,'o'),('red','LRG from other tracers',RUST,'s'),
       ('reverse','ELG + CMASS from LRG',TEAL,'D')]
WIDTH=[7.5,15.,30.,60.]
TICKS=['7.5′','15′','30′','60′']


def response():
    t=read('patch_estimates')
    t=t[(t.width==6.)&(t['mask']=='main')&(t.patch==15.)&(t['shift']==0.)&(t.radius==1.5)]
    f,axes=plt.subplots(1,2,figsize=(10.94,4.86),gridspec_kw={'width_ratios':[1.18,1.]})
    f.subplots_adjust(left=.172,right=.976,top=.78,bottom=.16,wspace=.14)
    ys=[5.4,4.4,3.4,2,1,0]
    labels=['Full LRG   B','Other → LRG   B','LRG → other   B',
            'Full LRG   T','Other → LRG   T','LRG → other   T']
    style=[('Original slope',INK,'D'),('Within 15′ patches',BLUE,'o'),('Within − ½ original',RUST,'s')]
    for j,y in enumerate(ys):
        role=POOLS[j%3][0]
        a=t[(t['sample']==role)&(t.field==('B' if j<3 else 'T'))]
        for i,method in enumerate(['baseline','local','half']):
            point(axes[int(i==2)],y+[.17,-.17,0.][i],lookup(a,method=method),*style[i][1:],1000.)
    for ax in axes:
        ax.axhline(2.7,c=GREY,lw=.7,alpha=.45)
        for y in [ys[0],ys[3]]:
            ax.axhspan(y-.45,y+.45,color=BLUE,lw=0,alpha=.055)
    rows(axes[0],ys,labels,'1.5′ slope  [nK per proxy unit]','a   Selective angular removal',(-47,95))
    rows(axes[1],ys,['']*6,'Paired contrast  [nK per proxy unit]','b   Is more than half retained?',(-47,56))
    legend(f,style,top=.994)
    save(f,'patch_response')


def grids():
    g=read('patch_support')
    g=g[(g['mask']=='main')&(g['shift']==0)]
    t=read('patch_estimates')
    first=lookup(t,sample='original',mask='main',width=6.,patch=15.,shift=0.,method='baseline',
                 field='B',radius=1.5).value
    t=t[(t['sample']=='original')&(t.width==6.)&(t.field=='B')&(t.method=='local')&(t.radius==1.5)]
    f,(a,b)=plt.subplots(1,2,figsize=(10.76,4.5))
    f.subplots_adjust(left=.073,right=.98,top=.78,bottom=.16,wspace=.28)
    y=np.arange(4)[::-1]
    for i,(name,label,c,m) in enumerate(POOLS):
        v=g[g['sample']==name].sort_values('patch')
        a.plot(y,v.share*100.,color=c,marker=m,lw=1.45,ms=5.5,label=label)
    a.set_xticks(y,TICKS)
    a.set_xlabel('Nominal patch width',labelpad=7)
    a.set_title('a   Relative information with equal noise',loc='left',pad=10)
    a.set_ylabel('Proxy power retained  [%]',labelpad=6)
    a.set_ylim(14,104)
    a.set_xlim(-.19,3.19)
    a.grid(axis='y',alpha=.17)
    a.legend(loc='lower left',bbox_to_anchor=(-.027,1.154),ncol=1,fontsize=8.3,
             labelspacing=.22,borderaxespad=0.)
    for i,(mask,shift,label,c,m) in enumerate([('main',0.,'Main',BLUE,'o'),('main',.5,'Shifted',INK,'D'),
                                               ('strict',0.,'Wide clearance',TEAL,'s')]):
        for yi,width in zip(y,WIDTH):
            point(b,yi+.21*(1-i),lookup(t,mask=mask,shift=shift,patch=width),c,m,1000.)
        b.plot([],[],marker=m,ls='none',c=c,label=label,ms=5)
    b.axvline(1000.*first,color=GREY,alpha=.9,lw=1.,ls='--')
    b.axhspan(1.6,2.4,color=BLUE,lw=0,alpha=.055)
    rows(b,y,TICKS,'Blackbody response  [nK per proxy unit]','b   Full LRG at 1.5′',(17,63))
    b.legend(loc='lower center',bbox_to_anchor=(.49,1.16),ncol=3,columnspacing=1.1,handletextpad=.3)
    save(f,'patch_grids')


def bounds():
    t=read('patch_bounds')
    t=t[(t['mask']=='main')&(t['shift']==0)&(t.field!='common_interval')]
    g=read('patch_wave')
    g=g[(g['sample']=='original')&(g['shift']==0)&(g.patch>0)]
    f,(a,b)=plt.subplots(1,2,figsize=(10.84,4.5))
    f.subplots_adjust(left=.083,right=.972,top=.78,bottom=.168,wspace=.265)
    for i,(key,c,m) in enumerate([('B',BLUE,'o'),('T',RUST,'s')]):
        v=t[t.field==key].sort_values('patch')
        x=np.arange(4)+(i-.5)*.115
        a.vlines(x,1000.*v.lower,1000.*v.minimum,lw=1.7,color=c)
        a.scatter(x,1000.*v.minimum,s=36,color=c,marker=m,label=key+'   estimate')
        a.scatter(x,1000.*v.lower,s=31,edgecolor=c,facecolor='white',marker=m,lw=1.25,
                  zorder=3,label=key+'   lower limit')
    a.grid(axis='y',alpha=.16)
    a.set_xticks(np.arange(4),TICKS)
    a.set_xlim(-.3,3.3)
    a.set_ylim(bottom=0.)
    a.set_title('a   Minimum common patch signal',loc='left',pad=10)
    a.set_xlabel('Nominal patch width',labelpad=7)
    a.set_ylabel('RMS over target union  [nK]',labelpad=6)
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.145),ncol=2,columnspacing=1.6,handletextpad=.4)
    for key,color,m in zip(WIDTH,[TEAL,BLUE,INK,RUST],['s','o','D','^']):
        x=g[g.patch==key].sort_values('wavelength')
        b.plot(np.arange(6),x.relative,color=color,marker=m,ms=4.7,lw=1.3,label=f'{key:g}′ patches')
    b.axhline(1.,color=GREY,ls='--',lw=1.)
    b.set_xticks(np.arange(6),TICKS+['120′','240′'])
    b.set_ylim(bottom=0.)
    b.set_title('b   Smooth interference on the full LRG sky',loc='left',pad=10)
    b.set_xlabel('Minimum local wavelength',labelpad=7)
    b.set_ylabel('RMS response / original response',labelpad=5)
    b.grid(axis='y',alpha=.16)
    b.legend(loc='lower center',bbox_to_anchor=(.5,1.145),ncol=2,columnspacing=1.3,handletextpad=.5)
    save(f,'patch_bounds')


if __name__=='__main__':
    response()
    grids()
    bounds()
