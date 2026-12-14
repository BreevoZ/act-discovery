"""Z119. Prediction, observed harmonic and paired phase experiment."""
import numpy as np
from .act_filter_figures import canvas,read,save,lookup,AREAS,BLUE,GREY,RUST,TEAL,INK


def wave(ax,table,tag):
    for area,lab,col,m in AREAS:
        for method in ['matched','disk']:
            q=table[(table.area==area)&(table.method==method)]
            x=q[tag].values
            y=q.relative.values
            if tag=='phase':
                x,y=np.r_[x,.5],np.r_[y,y[0]]
            fitted=method=='matched'
            ax.plot(x,y,lw=1.55 if fitted else .9,c=col,ls='-' if fitted else '--',
                    marker=m if fitted else None,ms=3.6,alpha=1. if fitted else .8,
                    label=lab if fitted else None)
    ax.set(xticks=[-.5,-.25,0.,.25,.5],xlim=(-.508,.508),ylim=(0.,2.12),
           xlabel='Position relative to row center   [pixel]',ylabel='Mean square  /  overall mean square')


def run():
    fig,(a,b,c,d)=canvas()
    fig.set_size_inches(11.7,7.9)
    fig.subplots_adjust(left=.101,right=.976,wspace=.39,hspace=.51)
    spacing=read('act_filter_alias_spacing')
    t=spacing[(spacing['case']=='car')&(spacing.area=='north')&
              (spacing.layer=='triple')&(spacing.edge==0.)]
    a.axvline(.5,c=GREY,lw=.95,ls='--')
    a.plot(t.step,t.actual*1000.,marker='o',c=INK,lw=1.7,label='Direct grid',ms=4.2)
    a.plot(t.step,t.predicted*1000.,marker='s',c=TEAL,lw=1.5,label='First order',ms=3.8)
    a.set(xlabel='Spacing of pixel rows   [arcmin]',ylabel='Response harmonic   [10⁻³]',
          xlim=(.284,1.017),ylim=(-4.,108.))
    a.set_title('a   Predicting the first cosine amplitude',loc='left',pad=10)
    a.legend(loc='upper left',fontsize=9)
    main=read('act_filter_alias_power_main')
    b.axvline(0.,lw=.9,c=GREY)
    for i,(area,lab,col,m) in enumerate(AREAS):
        for k,layer in enumerate(['y4','tsznull','cib4','triple','triple']):
            r=lookup(main,area=area,case='main',layer=layer,term='cy2',
                     method='disk' if k==4 else 'matched')
            b.errorbar(r.value,4.14-.28*i-k,xerr=[[r.value-r.low],[r.high-r.value]],
                c=col,fmt=m,ms=5.,lw=1.3,capsize=2,label=lab if k==0 else None)
    b.set_yticks(np.arange(5)[::-1],['Standard y','Temperature','CIB removed','Triple','Triple disk'])
    b.tick_params(axis='y',length=0)
    b.spines['left'].set_visible(False)
    b.set(xlim=(-.16,.85),ylim=(-.46,4.57),xlabel='Second cosine of relative power')
    b.set_title('b   Native ACT controls',loc='left',pad=10)
    b.legend(loc='upper right',fontsize=9)
    native=read('act_filter_alias_power_curve')
    wave(c,native[(native.axis=='row')&(native.layer=='triple')],'center')
    c.set_title('c   Triple map at native sampling phases',loc='left',pad=10)
    paired=read('act_filter_translate_curve')
    wave(d,paired[paired['case']=='main'],'phase')
    d.set_title('d   Same sky on eight translated grids',loc='left',pad=10)
    save(fig,'act_filter_alias')


if __name__=='__main__':
    run()
