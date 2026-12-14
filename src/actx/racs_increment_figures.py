"""Z87–88. Paired comparisons and effect of the older frequency coverage."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals

SAMPLES=[('south','ACT south',TEAL),('north','ACT north',RUST),
         ('both','ACT overlap',BLUE),('spt','SPT south',GREY)]
METRIC='Mean log score gain   [10⁻³ nats / source]'


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.139,right=.973,hspace=.63,wspace=.61)
    main=read('racs_increment_main')
    part=read('racs_increment_section')
    test=read('racs_increment_ablation_main')
    risk=read('racs_increment_ablation_risk')
    for ax in [a,c]:
        ax.axvline(0.,c=GREY,lw=.8)
    for j,(key,label,col) in enumerate(SAMPLES):
        t=lookup(main,target=key,case='main',section='all',metric='log',contrast='kink')
        intervals(a,t,col,3-j,1000.)
    style(a,[r[1] for r in SAMPLES],'a   Adding the absolute change',METRIC)
    width=.34
    for j,(key,label,col) in enumerate(SAMPLES[:2]):
        pieces=['small','moderate','large']
        sub=[lookup(part,target=key,case='main',section=g,contrast='kink') for g in pieces]
        x=np.arange(len(sub))+(j-.5)*width
        b.bar(x,[q.total for q in sub],width*.94,color=col,label=label)
        t=lookup(main,target=key,case='main',section='all',metric='log',contrast='kink')
        np.testing.assert_allclose(sum(q.total for q in sub),t.value*t.n,rtol=1.e-7)
    b.set(xticks=[0,1,2],xticklabels=['<0.05','0.05–0.20','≥0.20'],xlabel='Absolute local log difference',
          ylabel='Total log score gain   [nats]',ylim=(0.,60.))
    b.set_title('b   Contribution by size of change',loc='left',pad=10)
    b.legend(loc='upper center',ncol=2,fontsize=8.6)
    combos=[('no_old','Neither','none_'),('with_s','843','s_'),('with_n','1400','n_'),('kink','Both','')]
    for i,(k,label,prefix) in enumerate(combos):
        t=lookup(test,target='both',section='all',metric='log',contrast=k)
        intervals(c,t,BLUE,3-i,1000.)
        loss=[lookup(risk,target='both',section='all',model=prefix+z).loss for z in ['signed','full']]
        np.testing.assert_allclose(loss[0]-loss[1],t.value,rtol=1.e-7)
        d.plot(np.array(loss)*1000.,[3-i]*2,c=GREY,lw=1.3)
        for j,(v,col,m,txt) in enumerate(zip(loss,[RUST,TEAL],['s','o'],['Signed','+ size'],strict=True)):
            d.plot(v*1000.,3-i,m,color=col,ms=5,label=txt if i==0 else None)
    labels=[z[1] for z in combos]
    style(c,labels,'c   Older fluxes on identical ACT sky',METRIC)
    style(d,labels,'d   Loss for each forecast','Log loss   [10⁻³ nats / source]   ← better')
    d.set(ylim=(-.52,4.08))
    d.legend(loc='upper center',ncol=2,fontsize=8.5,handletextpad=.2,columnspacing=1.)
    save(fig,'racs_increment')


if __name__=='__main__':
    run()
