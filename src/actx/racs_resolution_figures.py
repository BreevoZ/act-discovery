"""Z99. Selection on comparable measured radio populations."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.158,right=.965,wspace=.65,hspace=.68)
    ow=read('racs_resolution_balance_main')
    v=read('racs_resolution_cells_main')
    h=read('racs_resolution_cells_support')
    order=[('plain','First flux'),('first','First + N'),('no_color','Two epochs'),
           ('joint','Two + N'),('peaks','Peaks + N'),('old','Older pair')]
    for j,(case,_) in enumerate(order):
        row=lookup(ow,term='site',case=case)
        intervals(a,row,TEAL if case in ['first','joint'] else BLUE,len(order)-1-j)
    style(a,[k[1] for k in order],'a   Overlap weights','Excess difference   [pp]')
    labels=['< −1.2','−1.2 to −0.9','−0.9 to −0.7','−0.7 to −0.5','−0.5 to −0.2','≥ −0.2']
    for j in range(6):
        q=lookup(v,case='main',term='site',band='band'+str(j))
        intervals(b,q,RUST if j>=4 else BLUE,5-j)
        z=[lookup(h,case='main',band='band'+str(j),flag=flag) for flag in [0,1]]
        np.testing.assert_allclose(z[1].site-z[0].site,q.value,atol=1.e-8)
        c.plot([r.site for r in z],[5-j]*2,lw=1.5,color=GREY,alpha=.75)
        for k,(color,marker) in enumerate([(TEAL,'o'),(RUST,'s')]):
            c.scatter(z[k].site,5-j,c=color,marker=marker,s=32.,zorder=2,label='Flag '+str(k) if j==0 else None)
    c.legend(loc='upper right',fontsize=9.)
    style(b,labels,'b   Exact cells by radio index','Excess difference   [pp]')
    style(c,labels,'c   Within shared cells','Excess at 40″   [pp]')
    options=[('main','All'),('fine','Finer cells'),('shape','+ first shape'),
             ('location','+ direction'),('ow_joint','Overlap'),('old_joint','On old sky'),
             ('old','Older pair')]
    for j,(case,_) in enumerate(options):
        row=lookup(v,case=case,term='site',band='flat_minus_steep')
        intervals(d,row,RUST if j==0 else BLUE,len(options)-1-j)
    style(d,[j[1] for j in options],'d   Flat minus steep','Difference of excess differences   [pp]')
    for ax in [a,b,d]:
        ax.axvline(0.,color=GREY,lw=.8)
    b.axhline(1.5,color=GREY,lw=.8,ls=':')
    c.axhline(1.5,color=GREY,lw=.8,ls=':')
    save(fig,'racs_resolution_cells')


if __name__=='__main__':
    run()
