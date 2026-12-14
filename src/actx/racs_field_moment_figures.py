"""Z91. Direct contrasts between field and source variance predictions."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals
from .racs_dispersion_figures import SAMPLES


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.144,right=.967,top=.874,hspace=.64,wspace=.65)
    data=read('racs_dispersion_field_main')
    main=data[(data['mode']>10.)&(data['mode']<13.)]
    if not main.valid.all():
        raise ValueError('unsupported point')
    first=dict(independent='Per source',Q='Measured',shared='Per field')
    def panel(ax,items,title,xlabel,term=None):
        ax.axvline(0.,color=GREY,lw=.8)
        for j,key in enumerate(items):
            for i,(sample,label,col,mark) in enumerate(SAMPLES):
                row=lookup(main,target=sample,case=key if term else 'main',term=term or key)
                intervals(ax,row,col,len(items)-1-j+.23-.23*i,1.,mark)
        style(ax,list(items.values()),title,xlabel)
    panel(a,first,'a   Same-field moment','Normalized pair product')
    panel(b,dict(deficit='Field − data',excess='Data − source',separation='Field − source'),
             'b   Paired comparisons','Difference')
    panel(c,dict(main='Primary',involved='Participation',equal='Equal fields',
                 same_code='Same code',different_code='Other code'),
             'c   Reweighting or restricting pairs','Field prediction − data','deficit')
    sim=read('racs_dispersion_field_simulation')
    x=np.arange(3)
    for j,(model,txt,color) in enumerate([('two','Two scales',TEAL),('gamma','Continuous',RUST)]):
        high=[]
        for key,_,_,_ in SAMPLES:
            hit=lookup(sim,target=key,term='deficit',family=model,share=0.)
            high.append(hit.rejection*100.)
        d.bar(x+.34*(j-.5),high,.31,color=color,label=txt)
    d.set(xticks=x,xticklabels=[z[1] for z in SAMPLES],ylabel='Detection probability   [%]',ylim=(0.,120.))
    d.set_yticks(np.arange(0,101,20))
    d.set_title('d   Power for independent sources',loc='left',pad=10)
    d.legend(loc='upper center',ncol=2,fontsize=8.5,columnspacing=1.1)
    legend(fig,[z[1:] for z in SAMPLES])
    save(fig,'racs_field_moment')


if __name__=='__main__':
    run()
