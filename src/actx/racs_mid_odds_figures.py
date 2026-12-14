"""Z102. Visual check of the fixed-margin explanation and event sharing."""
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals


def run():
    v=read('racs_mid_odds_main')
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.167,right=.97,top=.87,wspace=.69,hspace=.69)
    cases=[('south','main','ACT south'),('spt','main','SPT'),('north','main','ACT north'),
           ('north','prior','North NVSS')]
    for j,(area,case,_) in enumerate(cases):
        key=dict(area=area,case=case)
        for ax,group in [(a,'joint'),(b,'interaction')]:
            q=lookup(v,**key,term='log_or',group=group)
            ax.errorbar(q.ratio,3-j,xerr=[[q.ratio-q.lower],[q.upper-q.ratio]],
                        fmt='o',color=BLUE,capsize=2.,lw=1.6,ms=5.)
        for offset,term,col,mk in [(.14,'observed',TEAL,'o'),(-.14,'common',RUST,'s')]:
            row=lookup(v,**key,group='interaction',term=term)
            intervals(c,row,col,3-j+offset,1.,mk)
    labels=[row[2] for row in cases]
    for ax in [a,b]:
        ax.axvline(1.,color=GREY,lw=.9)
        ax.set_xscale('log')
        ax.set_xticks([.5,1.,2.,4.],['0.5','1','2','4'])
        ax.minorticks_off()
        ax.set_xlim(.46,4.9)
    style(a,labels,'a   Conditional odds','Flag 1 / flag 0')
    style(b,labels,'b   Odds ratio interaction','Flat OR / steep OR')
    c.axvline(0.,color=GREY,lw=.9)
    style(c,labels,'c   Incidence by spectrum','Flat minus steep   [pp]')
    events=[('act','ACT'),('spt','SPT'),('both','Both'),('only_act','ACT only'),
            ('only_spt','SPT only'),('difference','ACT − SPT')]
    for j,(term,_) in enumerate(events):
        row=lookup(v,area='shared',case='main',group='interaction',term=term)
        intervals(d,row,TEAL if j==2 else BLUE,5-j,1.,'D' if j==2 else 'o')
    d.axvline(0.,color=GREY,lw=.9)
    style(d,[q[1] for q in events],'d   Same 7,039 positions','Flat minus steep   [pp]')
    legend(fig,[('Observed central events',TEAL,'o'),('Common odds projection in panel c',RUST,'s')])
    save(fig,'racs_mid_odds')


if __name__=='__main__':
    run()
