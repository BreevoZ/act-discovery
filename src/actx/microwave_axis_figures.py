"""Z57. Alternate holes and the estimator built from reflected pairs."""
import numpy as np
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup
from .microwave_center_figures import TAGS,canvas,paired


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(wspace=.53,hspace=.52)
    t=read('microwave_axis_test')
    r=read('microwave_axis_checks')
    points={}
    for tag,_,_ in TAGS:
        q=lookup(t,tag=tag,term='score')
        points[tag]=[(1000*q.value,1000*q.se)]
        for key,rotate in [('west',0),('north',0),('miss',0),('hit',0),('all',1)]:
            v=lookup(r,tag=tag,sample=key,rotation=rotate)
            points[tag].append((1000*v.score,1000*v.se))
    paired(a,['All','West','North','Miss','Hit','Rotated'],points,
           'a   Transfer to one-axis holes','A gain over counts   [10⁻³ bits / field]',(0.,))
    t=read('microwave_axis_matched')
    for tag,_,_ in TAGS:
        points[tag]=[]
        for sample in ['unadjusted','adjusted','miss','hit']:
            q=lookup(t,tag=tag,term='dipole',sample=sample)
            points[tag].append((1000*q.difference,1000*q.se))
    paired(b,['Base match','Radio match','Miss only','Hit only'],points,
           'b   Compare like directions at 4–5′','B − A dipole in Δy   [10⁻⁹]',(0.,))
    t=read('microwave_reflection_profile')
    for ax,kind,letter in [(c,'A','c'),(d,'B','d')]:
        ax.axhline(0.,color=GREY,lw=.8)
        for (tag,col,marker),delta in zip(TAGS,[-.05,.05]):
            v=t[(t.group==kind)&(t.tag==tag)&(t.status=='all')&(t.axis=='both')&(t.low==4.)]
            x,y=np.array([(q.dipole,q.dipole_se) for q in
                          [lookup(v,center=k) for k in ['opposite','common','matching']]]).T
            ax.errorbar(np.arange(3)+delta,x*1000.,yerr=1960*y,c=col,marker=marker,ms=5.,capsize=2.,
                        label=tag.upper(),lw=1.45)
        ax.set(xlim=(-.25,2.25),xticks=[0,1,2],xticklabels=['Opposite','Shared','Matching'],
               ylim=(-65.,73.),xlabel='Trial center',ylabel='Reflected Δy dipole   [10⁻⁹]')
        ax.set_title(letter+'   '+kind+' holes, paired pixels at 4–5′',loc='left',pad=10)
        ax.legend(fontsize=9.,loc='lower left',ncol=2)
    save(fig,'microwave_axis')


if __name__=='__main__':
    run()
