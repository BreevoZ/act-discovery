"""Z96. Local angular filters and the scale dependence of ACT radio slopes."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals

STYLES=[('low','Low',TEAL,'o'),('mid','Middle',RUST,'s'),('high','High',BLUE,'D')]


def run():
    rad=read('racs_modes_radial')
    spec=read('racs_modes_spectral')
    slopes=read('racs_modes_main')
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.124,right=.976,top=.88,hspace=.63,wspace=.61)
    for ax in (a,b):
        ax.axhline(0.,lw=.8,color=GREY,zorder=0)
    for ax in (c,d):
        ax.axvline(0.,lw=.8,color=GREY,zorder=0)
    for i,(key,label,color,marker) in enumerate(STYLES):
        u=rad[rad['mode']==key]
        a.plot(u.radius,u.value/u.value.iloc[0],color=color,lw=1.6)
        t=spec[spec['mode']==key]
        b.plot(t.ell/1000.,t.accumulated,color=color,lw=1.6)
    a.set(xlabel='Distance from center   [arcmin]',ylabel='Weight / central weight',xlim=(0.,9.6))
    b.set(xlabel='Multipole ℓ   [thousands]',ylabel='Cumulative energy',xlim=(0.,17.5))
    for x in [4.,11.,17.]:
        b.axvline(x,ls=':',color=GREY,lw=1.)
    a.set_title('a   Compensated cap weights',loc='left',pad=9)
    b.set_title('b   Angular support',loc='left',pad=9)
    for i,(key,label,color,marker) in enumerate(STYLES):
        targets={0:[(0,'y4'),(1,'cib4'),(2,'triple')],1:[(0,'y4'),(1,'cib4')],2:[(0,'y4')]}
        for j,layer in targets[i]:
            r=lookup(slopes,case='main',pivot='high',term=layer+'_'+key,slot='pair')
            intervals(c,r,color,2-j+(len(targets)-j-1)*.119-i*.238,1.,marker)
    style(c,['Standard','CIB null','Triple'],'c   Color slopes at fixed 1400 MHz','Peak y per index unit   [10⁻⁶]')
    terms={'y_triple_low':'Y − triple, low','y_cib_mid':'Y − CIB, mid','mid_low_y':'Y, mid − low'}
    for i,k in enumerate(terms):
        r=lookup(slopes,case='main',pivot='high',term=k,slot='pair')
        intervals(d,r,GREY,2-i,1.,'o')
    style(d,list(terms.values()),'d   Three paired contrasts','Slope difference   [10⁻⁶]')
    legend(fig,[v[1:] for v in STYLES])
    save(fig,'racs_modes')


if __name__=='__main__':
    run()
