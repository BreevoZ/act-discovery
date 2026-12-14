"""Z79 and Z79b. Survey counts, phase, clustering and threshold contrasts."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .radio_scatter_figures import intervals,style
from .microwave_center_figures import canvas

SETS=[('sumss','overlap','SUMSS',TEAL,'o'),('sumss','extension','Farther south',RUST,'s'),
      ('nvss','overlap','NVSS',BLUE,'D'),('difference','overlap','Difference',TEAL,'^')]


def tests(ax):
    t=read('radio_mirror_main')
    ax.axvline(0.,lw=.8,c=GREY)
    ax.axhline(.5,lw=.7,c=GREY,alpha=.45)
    for j,(tag,area,_,c,mk) in enumerate(SETS):
        z=lookup(t,tag=tag,area=area,term='beta',case='main')
        intervals(ax,z,c,3-j,mark=mk)
    style(ax,[k[2] for k in SETS],'a   Conditional number counts','Log density slope / deg²')


def phase(ax):
    t=read('radio_mirror_phase')
    ax.axhline(0.,lw=.8,c=GREY)
    ax.axvline(.5,lw=.8,c=GREY,ls='--')
    for tag,area,name,col,mk in SETS[:3]:
        z=t[(t.tag==tag)&(t.area==area)].sort_values('phase')
        np.testing.assert_allclose(z.phase,np.arange(48)/48.)
        x=np.r_[z.phase,1.]
        y=np.r_[z.beta,z.beta.iloc[0]]
        ax.plot(x,y,c=col,lw=1.5,label=name)
        ax.scatter(x[::12],y[::12],s=20.,color=col,marker=mk,zorder=3)
    ax.set(xlim=(-.02,1.02),ylim=(-.069,.090),xticks=np.arange(5)*.25,
           xlabel='RA shift / 3.75°',ylabel='Log density slope / deg²')
    ax.set_title('b   Same components at every phase',loc='left',pad=10)
    ax.legend(loc='upper center',ncol=3,columnspacing=1.,fontsize=8.4,handlelength=1.5)


def error(ax):
    t=read('radio_mirror_check_chain')
    w=read('radio_mirror_check_block')
    ax.axhspan(w.jack.min(),w.jack.max(),facecolor=TEAL,alpha=.12,label='RA refits')
    labels=['0','5','15','30','60','90','180']
    a=np.arange(len(t))
    np.testing.assert_equal(t.radius.values,np.array(labels,float))
    ax.plot(a,t.independent,ls='--',c=RUST,marker='s',ms=4.2,label='Ignore covariance')
    ax.plot(a,t.se,c=TEAL,marker='o',ms=4.7,label='Use covariance')
    ax.set(xticks=a,xticklabels=labels,xlabel='Linking distance   [arcsec]',
           ylabel='SE of slope difference',ylim=(0.,.039))
    ax.set_title('c   Shared sky and object covariance',loc='left',pad=10)
    ax.legend(loc='center right',fontsize=8.5)


def curve(ax):
    z=read('radio_mirror_check_curve')
    t=z[(z.tag=='difference')&(z.width==7.5)&(z.term=='gain')]
    x=t.scale.values*40.
    ax.axhline(0.,lw=.8,c=GREY)
    ax.axvline(40.,c=GREY,lw=.9,ls='--')
    a=lookup(read('radio_parity_main'),sample='discovery',term='peak',case='main')
    b=-a.value*np.log(1400./843.)
    ax.axhline(b,lw=1.4,ls='--',c=RUST,label='Peak proxy')
    ax.errorbar(x,t.value,yerr=t.se,fmt='o-',c=TEAL,lw=1.3,ms=4.7,capsize=2.,
                label='Counts')
    ax.set_xscale('log')
    ax.set(xlabel='SUMSS peak cut   [mJy / beam]',ylabel='Implied log flux shift / deg²',
           ylim=(-.081,.017))
    ax.set_xticks([30,40,60,80,110],['30','40','60','80','110'])
    ax.minorticks_off()
    ax.set_title('d   Differential flux scale',loc='left',pad=10)
    ax.legend(loc='upper right',ncol=2,fontsize=8.6)


if __name__=='__main__':
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.142,right=.971,wspace=.52,hspace=.58)
    tests(a)
    phase(b)
    error(c)
    curve(d)
    save(fig,'radio_mirror')
