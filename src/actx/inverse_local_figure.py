"""Z36b. Precision on a fixed footprint and distribution of the conditional bias checks."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,TEAL,RUST,INK,GREY,lookup,legend
from .rank_figures import cross

FIELDS=[('y4','Ordinary y'),('cib4','One CIB constraint')]
KEYS=[('base','60′ fit',BLUE),('short','3.7′ fit',RUST)]
LEVELS=['Direct','Linear\nsubtraction','Integrate\ntest masks','Both\nsteps']
TERMS=['raw','nonlinear','projected','remainder']


def render():
    rows=read('inverse_local_terms')
    check=read('inverse_local_test')
    samples=read('inverse_local_masks')
    fig,(a,b)=plt.subplots(1,2,figsize=(11.65,4.92),gridspec_kw={'width_ratios':[1.15,1.]})
    fig.subplots_adjust(top=.8,bottom=.186,left=.085,right=.98,wspace=.48)
    styles=[(t+'  ·  '+q,c,m) for _,t,c in KEYS for (_,q),m in zip(FIELDS,['o','s'])]
    legend(fig,styles,1.)
    a.set_title('a   Sampling error of the mean bias',loc='left',pad=12)
    a.set(yscale='log',ylim=(.0026,.88),ylabel='Monte Carlo error   [% of prediction]')
    a.set_yticks([.003,.01,.03,.1,.3],['.003','.01','.03','.1','.3'])
    a.set_xticks(np.arange(4),LEVELS)
    a.grid(axis='y',alpha=.15)
    for i,(model,label,c) in enumerate(KEYS):
        for j,(field,title) in enumerate(FIELDS):
            row=lookup(check,model=model,field=field)
            meta=dict(model=model,field=field)
            x=np.arange(4)+.092*(2*i+j-1.5)
            se=[lookup(rows,**meta,term=k).mcse/row.truth*100. for k in TERMS]
            a.scatter(x,se,color=c,marker='os'[j],s=37,edgecolors='white',lw=.8,zorder=4)
            for t in range(4):
                a.plot([x[t],x[t]],[.0026,se[t]],color=c,lw=.95,alpha=.33)
            h=3.-i*2.-j*.68
            q=samples[(samples.model==model)&(samples.field==field)]
            v=q.groupby('draw').remainder.mean().to_numpy()*100./row.truth
            np.testing.assert_allclose(v.mean(),row.value/row.truth*100.,atol=1.e-10)
            b.scatter(v,np.full(len(v),h),color=c,marker='os'[j],s=15,edgecolors='none',alpha=.31)
            b.errorbar(v.mean(),h,xerr=(row.family_hi-row.value)*100./row.truth,
                       fmt='os'[j],markeredgecolor='white',mew=.75,ms=6.5,elinewidth=1.8,
                       capsize=2.6,color=c,zorder=4)
    cross(b)
    b.set_title('b   Remaining bias estimate',loc='left',pad=12)
    b.set_xlabel('Bias   [% of prediction]',labelpad=7)
    b.set_ylim(-.12,3.52)
    b.set_yticks([3,2.32,1,.32],['60′, ordinary','60′, CIB','3.7′, ordinary','3.7′, CIB'])
    b.tick_params(axis='y',length=0,pad=5)
    b.spines['left'].set_visible(False)
    b.axhline(1.66,color=GREY,lw=.8,alpha=.3)
    b.margins(x=.07)
    save(fig,'inverse_local')


if __name__=='__main__':
    render()
