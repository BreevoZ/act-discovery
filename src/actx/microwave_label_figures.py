"""Z55. Recovered labels, score changes and a random-source counterexample."""
import numpy as np
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup
from .microwave_center_figures import TAGS,canvas,paired


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(wspace=.47,hspace=.54)
    m=read('microwave_label_metrics')
    for tag,col,mark in TAGS:
        for status,ls in [('miss','-'),('hit','--')]:
            q=m[(m.tag==tag)&(m.status==status)]
            val=[100*lookup(q,model=model).accuracy for model in ['count','temperature','all']]
            a.plot(np.arange(3),val,marker=mark,ms=5.,ls=ls,c=col,label=tag.upper()+' '+status)
    a.set(xticks=np.arange(3),xticklabels=['Counts','T','All four'],xlim=(-.12,2.12),
          ylabel='Correct label   [%]',ylim=(25.,54.))
    a.set_title('a   Four possible positions per field',loc='left',pad=10)
    a.legend(loc='upper left',fontsize=8.4)
    t=read('microwave_label_test')
    points={}
    for tag,_,_ in TAGS:
        points[tag]=[]
        for case in ['count','temperature']:
            for status in ['miss','hit']:
                v=lookup(t,tag=tag,against=case,status=status)
                points[tag].append((v.bits,v.se))
    paired(b,['Miss   vs counts','Hit   vs counts','Miss   vs T','Hit   vs T'],points,
           'b   Improvement with all four gradients','Log score gain   [bits / field]',(0.,))
    b.set_xlim(-.012,.37)
    t=read('microwave_label_subsets')
    for tag,_,_ in TAGS:
        points[tag]=[]
        for name in ['y4','cib4','cib4_minus_y4','tsznull','y4+cib4+triple','y4+tsznull+cib4+triple']:
            v=lookup(t,tag=tag,status='miss',maps=name)
            points[tag].append((v.gain,v.se))
    paired(c,['Standard y','CIB constraint','Difference','T','Three y maps','All four'],points,
           'c   No radio match at the corner','Gain over counts   [bits / field]',(0.,))
    c.set_xlim(-.012,.37)
    t=read('microwave_label_simulation')
    for tag,_,_ in TAGS:
        points[tag]=[]
        for case in ['no_source','fixed_corner','independent','uniform30','uniform60','combined']:
            v=lookup(t,tag=tag,case=case)
            points[tag].append((v.temperature,v.temperature_sd))
    paired(d,['None','Centered','Shuffled','T   30 μK','T   60 μK','T and y'],points,
           'd   Injected sources on real backgrounds','Gain over T   [bits / field]',(0.,))
    d.set_xlim(-.012,.252)
    d.legend(loc='upper right',fontsize=9.)
    save(fig,'microwave_label')


if __name__=='__main__':
    run()
