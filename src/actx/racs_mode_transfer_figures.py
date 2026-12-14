"""Z97. Predictions, paired uncertainties and finite ratio intervals."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.146,right=.975,top=.872,hspace=.68,wspace=.61)
    v=read('racs_modes_transfer_main')
    z=read('racs_modes_ratio_sets')
    styles=[('observed','From map',TEAL,'o'),('predicted','From middle band',RUST,'s')]
    for ax,metric,title,label in [(a,'color','a   Standard y slope','y per index unit   [10⁻⁶]'),
                            (b,'mean','b   Standard y mean','Paired y   [10⁻⁶]')]:
        for h,r in enumerate([1.2,2.1,2.4]):
            for i,(name,desc,col,mark) in enumerate(styles):
                row=lookup(v,case='main',pivot='high',trial=0,term=name,layer='y4',
                           slot='pair',metric=metric,radius=r)
                intervals(ax,row,col,2-h+.15-.30*i,1.,mark)
        ax.axvline(0.,color=GREY,lw=.8)
        style(ax,['1.2′','2.1′','2.4′'],title,label)
    order=[('color','y4','Y slope'),('mean','y4','Y mean'),
           ('color','cib4','CIB null slope'),('mean','cib4','CIB null mean')]
    for j,(metric,layer,_) in enumerate(order):
        r=lookup(v,case='main',pivot='high',trial=0,term='residual',layer=layer,
                     slot='pair',metric=metric,radius=2.1)
        intervals(c,r,BLUE,3-j)
        t=lookup(z,metric=metric,layer=layer)
        if not t.bounded:
            raise ValueError('plot requires finite interval')
        d.errorbar(t.ratio,3-j,xerr=[[t.ratio-t.low],[t.high-t.ratio]],color=BLUE,
                   fmt='o',ms=5.,capsize=2.,lw=1.5)
    c.axvline(0.,color=GREY,lw=.8)
    d.axvline(1.,color=GREY,lw=.8)
    labels=[k[2] for k in order]
    style(c,labels,'c   Difference at 2.1′','Observed − predicted   [10⁻⁶]')
    style(d,labels,'d   Ratio at 2.1′','Observed / predicted')
    legend(fig,[j[1:] for j in styles])
    save(fig,'racs_modes_transfer')


if __name__=='__main__':
    run()
