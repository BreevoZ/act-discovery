"""Z101. Absolute risk contrasts and their sensitivity across instruments."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.16,right=.967,top=.867,wspace=.66,hspace=.63)
    v=read('racs_mid_replication_main')
    h=read('racs_mid_replication_support')
    areas=[('south','ACT south',TEAL,'o'),('spt','SPT synchrotron',RUST,'s')]
    order=[('steep','Steep'),('flat','Flat'),('flat_minus_steep','Flat − steep')]
    for j,(area,_,col,mk) in enumerate(areas):
        for k,(key,_) in enumerate(order):
            row=lookup(v,case='main',area=area,band=key,term='site')
            intervals(b,row,col,2-k+.135-.27*j,1.,mk)
            if k==2:
                continue
            vals=[lookup(h,area=area,case='main',band=key,flag=i).value for i in [0,1]]
            np.testing.assert_allclose(vals[1]-vals[0],row.value,atol=1.e-8)
            a.plot(vals,[2-2*k+.19-.38*j]*2,c=col,lw=1.45)
            for i,val in enumerate(vals):
                a.scatter(val,2-2*k+.19-.38*j,facecolor=col if i else 'white',edgecolor=col,
                          s=37.,marker=mk,linewidths=1.5,zorder=3)
        checks=[('main','match20','20″ radius'),('main','site_off','24′ controls'),('first','site','First flux'),
                ('fine','site','Finer cells'),('location','site','+ direction'),('mid_compact','site','Mid flag 0')]
        for k,(case,term,_) in enumerate(checks):
            row=lookup(v,case=case,area=area,band='flat_minus_steep',term=term)
            intervals(c,row,col,5-k+.145-.29*j,1.,mk)
    a.axvline(0.,color=GREY,lw=.8)
    a.set_yticks([2.,0.],['Steep','Flat'],fontsize=9.5)
    a.tick_params(axis='y',length=0)
    a.spines['left'].set_visible(False)
    a.set_title('a   Rates within shared cells',loc='left',pad=10)
    a.set(xlim=(-2.,57.),ylim=(-.68,2.68),xlabel='Flag 0 (open) and flag 1 (filled)   [%]')
    style(b,[j[1] for j in order],'b   Resolution contrasts','Excess difference   [pp]')
    style(c,[j[2] for j in checks],'c   Checks in the south','Flat minus steep   [pp]')
    cases=[('prior','Original NVSS'),('nvss','NVSS'),('matched','Mid'),('change_index','Mid − NVSS')]
    for k,(case,_) in enumerate(cases):
        row=lookup(v,case=case,area='north',band='flat_minus_steep',term='site')
        intervals(d,row,BLUE,3-k)
    style(d,[j[1] for j in cases],'d   ACT north','Flat minus steep   [pp]')
    for ax in [b,c,d]:
        ax.axvline(0.,color=GREY,lw=.8)
    legend(fig,[j[1:] for j in areas])
    save(fig,'racs_mid_replication')


if __name__=='__main__':
    run()
