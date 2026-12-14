"""Z110. Within-class ACT contrasts and exploratory imbalances in size."""
import numpy as np
from .microwave_center_figures import canvas
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup


def compare(ax,spec,rows,title,label,lim,factor=1.):
    ax.axvline(0.,c=GREY,lw=.9,ymax=.875)
    n=len(rows)
    for j,(name,c,mark,table,key,extra) in enumerate(spec):
        dy=.15 if j==0 else -.15
        for i,(_,kw) in enumerate(rows):
            r=lookup(table,term=key,**kw,**extra)
            err=np.array([[r.value-r.low],[r.high-r.value]])*factor
            ax.errorbar(factor*r.value,n-1-i+dy,xerr=err,c=c,fmt=mark,capsize=2.6,
                        ms=5.1,elinewidth=1.4,label=name if i==0 else None)
    ax.set_yticks(np.arange(n)[::-1],[s for s,_ in rows],fontsize=9.2)
    ax.tick_params(axis='y',length=0)
    ax.set(ylim=(-.53,n+.45),xlim=lim,xlabel=label)
    ax.spines['left'].set_visible(False)
    ax.legend(loc='upper center',ncol=2,columnspacing=1.3,handletextpad=.4,borderaxespad=.16,
              fontsize=9.3)
    ax.set_title(title,loc='left',pad=9)


def run():
    t=read('racs_repeat_act_main')
    z=read('racs_repeat_act_variants')
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.139,wspace=.61,hspace=.51)
    surveys=[('ACT total',dict(area='act')),('ACT north',dict(area='north')),
          ('ACT south',dict(area='south')),('SPT-SZ',dict(area='spt')),('AT20G',dict(area='at20'))]
    variants=[('Main',dict(case='main')),('Finer bins',dict(case='fine')),
              ('Add low2 size',dict(case='low2')),('Add mid size',dict(case='mid')),
              ('Add change',dict(case='change')),('Omit AT20G',dict(case='no_at20'))]
    base=dict(flag=1,band='flat')
    for ax,tab,rows,title in [(a,t,surveys,'a   Resolved, flat spectra'),(b,z,variants,'b   ACT balance and sample checks')]:
        compare(ax,[('Direct',GREY,'s',tab,'same',base),('Local correction',TEAL,'o',tab,'local',base)],
                rows,title,'Alignment difference   (match − nonmatch)',(-.77,.77))
    for ax,term,title,xlab in [
        (c,'amp2','c   Low2 anisotropy, exploratory','Difference in spin amplitude   [× 10⁻²]'),
        (d,'width_mid','d   Mid concentration, exploratory','Difference in total / peak   [× 10⁻²]')]:
        spec=[('Flat',RUST,'o',t,term,base),('Steep',BLUE,'D',t,term,dict(flag=1,band='steep'))]
        compare(ax,spec,surveys,title,xlab,(-7.,3.5) if ax==d else (-4.6,1.9),100.)
    save(fig,'racs_repeat_act')


if __name__=='__main__':
    run()
