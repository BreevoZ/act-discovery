"""Z118. Angular support and the failure near a response zero."""
import numpy as np
from .act_filter_figures import canvas,read,save,LABELS,GREY,INK,BLUE,RUST,TEAL


def run():
    fig,(a,b,c,d)=canvas()
    fig.set_size_inches(11.9,7.9)
    fig.subplots_adjust(left=.097,right=.97,wspace=.34,hspace=.46)
    strips=read('act_filter_strips_main')
    signed=read('act_filter_signed')
    for layer,label,col in LABELS:
        q=strips[(strips.layer==layer)&(strips.n==512)&(strips.degree==8)]
        g=q.groupby('lo').relative
        x=(g.median().index.values+250.)/1000.
        a.fill_between(x,g.min(),g.max(),color=col,alpha=.12)
        a.semilogy(x,g.median(),color=col,lw=1.7,label=label)
        if layer=='triple':
            continue
        q=signed[(signed.layer==layer)&(signed.roll==0.)&(signed.area=='north')&(signed.limit<=20000)]
        x=q.limit/1000.
        b.fill_between(x,q.low,q.high,color=col,alpha=.13)
        b.plot(x,q.value,color=col,label=label,lw=1.7)
        z=q[q.limit==(11000 if layer=='cib4' else 17000)]
        b.plot(z.limit/1000.,z.value,'o',color=col,ms=6)
    a.set(xlim=(0.,21.),ylim=(1.e-16,30.),xlabel='Projected angular wavenumber   [10³]',
          ylabel='Relative median strip power',xticks=[0.,4.,8.,11.,14.,17.,20.])
    for k in [4.,11.,17.]:
        a.axvline(k,lw=.7,color=GREY,ls='--')
    a.set_title('a   Angular support on the released maps',loc='left',pad=9)
    a.legend(loc='lower left',bbox_to_anchor=(.235,.21),fontsize=8.,handlelength=1.6)
    b.axhline(1.,color=GREY,ls='--',lw=1.)
    b.set(xlim=(2.3,20.3),ylim=(.65,2.07),xlabel='Sharp upper multipole   [10³]',
          ylabel='Relative response per unit RMS')
    b.set_title('b   Holding the trained filters fixed',loc='left',pad=9)

    for roll,name,col in [(0.,'Sharp',INK),(.2,'Cosine rolloff',RUST)]:
        q=signed[(signed.layer=='triple')&(signed.roll==roll)&(signed.area=='north')&
                 (signed.limit<=5000)]
        x=q.limit/1000.
        c.fill_between(x,q.low,q.high,color=col,alpha=.15)
        c.plot(x,q.value,'o-',color=col,label=name,ms=4.8,lw=1.7)
    for y in [0.,1.]:
        c.axhline(y,color=GREY,ls='--' if y else '-',lw=.85)
    c.axvline(4.,color=GREY,ls=':',lw=1.15)
    c.set(xlim=(2.46,5.04),ylim=(-.69,1.76),xlabel='Assumed upper multipole   [10³]',
          ylabel='Relative response per unit RMS')
    c.legend(loc='upper left',fontsize=9)
    c.set_title('c   Triple deprojection near its upper band',loc='left',pad=9)
    phase=read('act_filter_phase_curve')
    d.axhline(0.,color=GREY,lw=.8)
    for taper,color,label in [(0.,INK,'Hard edge'),(.5,TEAL,'0.5′ taper'),(1.,RUST,'1′ taper')]:
        q=phase[(phase.layer=='triple')&(phase.area=='north')&(phase.axis=='y')&
                (phase.taper==taper)]
        d.plot(q.x,q['mean']*1000.,'-',lw=1.8,color=color,label=label)
    d.set(xlim=(-.5,.5),ylim=(-23.,23.),xticks=[-.5,-.25,0.,.25,.5],
          xlabel='Position relative to row center   [pixel]',ylabel='Response   [10⁻³ of nominal peak]')
    d.legend(loc='lower center',fontsize=8.5,ncol=3,columnspacing=.9,handlelength=1.6)
    d.set_title('d   Fixed coefficients, cutoff at 4,000',loc='left',pad=9)
    save(fig,'act_filter_band')


if __name__=='__main__':
    run()
