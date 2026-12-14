"""Z82–83. Out-of-strip prediction, mask selection and paired frequency controls."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .radio_scatter_figures import intervals,style
from .microwave_center_figures import canvas

TASKS=[('site',TEAL,'o','Center'),('failed',RUST,'s','Rejection')]


def spread(t):
    if len(t)!=7:
        raise ValueError('deletion grids')
    row=t.iloc[0].copy()
    row.low=t.low.min()
    row.high=t.high.max()
    return row


def panel(ax,labels,get,title,xlabel,scale):
    ax.axvline(0.,lw=.8,c=GREY,alpha=.85)
    for k,(task,col,mark,_) in enumerate(TASKS):
        for i,case in enumerate(labels):
            row=get(task,case)
            intervals(ax,row,col,len(labels)-1-i+.145-.29*k,scale,mark)
    style(ax,list(labels.values()),title,xlabel)


def phase():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.134,right=.973,hspace=.60,wspace=.58)
    u=read('radio_act_phase_main')
    panel(a,dict(south='S2',overlap='S1',twice='2 × S2',reverse='Reverse'),
        lambda task,key:lookup(u,task=task,section='all',metric='log',case=key),
        'a   Log score on the opposite strip','Gain per source   [×1000]',1000.)
    z=read('radio_act_phase_summary')
    b.axhline(0.,c=GREY,lw=.8)
    for j,(case,label,col,mk) in enumerate([('raw','Raw',GREY,'D'),('south','S2',BLUE,'o')]):
        rows=[lookup(z,task=task,case=case,section=area)
             for task,_,_,_ in TASKS for area in ['south','north']]
        x=np.arange(4)+.16*j-.08
        y=[100.*(r.predicted-r.events/r.n) for r in rows]
        b.vlines(x,0.,y,colors=col,lw=1.55)
        b.plot(x,y,ls='none',color=col,marker=mk,ms=5.,label=label)
    b.set(xticks=np.arange(4),xticklabels=['Center S','Center N','Reject S','Reject N'],
          xlabel='Outcome and test strip',ylabel='Predicted − observed   [pp]',ylim=(-4.3,5.3))
    b.tick_params(axis='x',labelsize=8.7)
    b.legend(loc='lower right',fontsize=8.5,ncol=2,columnspacing=.55)
    b.set_title('b   Calibration of the mean rate',loc='left',pad=10)
    v=read('radio_act_phase_conditional')
    v=v[(v.area=='all')&(v.band=='all')]
    panel(c,dict(flux='Flux only',raw='Raw α',south='S2',overlap='S1',reverse='Reverse'),
        lambda task,k:spread(v[(v.term==task)&(v['case']==k)]),
        'c   Residual dependence on Q','Probability slope   [pp / deg²]',100.)
    w=read('radio_act_phase_change')
    d.axvline(0.,lw=.8,c=GREY)
    for j,(band,mode) in enumerate([('original','binary'),('faint','continuous')]):
        for i,area in enumerate(['south','north']):
            t=w[(w.band==band)&(w['mode']==mode)&(w.area==area)&(w['case']=='south')&
                (w.term=='S_gap')]
            row=spread(t)
            row.value=row.delta
            intervals(d,row,BLUE,3-2*j-i,100.,'D')
    style(d,['Bright S','Bright N','Faint S','Faint N'],'d   Change in clearance effect',
          'S2 estimate − raw   [pp]')
    for _,col,mk,label in TASKS:
        a.plot([],[],color=col,marker=mk,ls='none',label=label)
    fig.legend(*a.get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.52,1.005),
             frameon=False,ncol=2,fontsize=9.,handletextpad=.35)
    save(fig,'radio_act_phase')


def inverse():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.128,right=.972,hspace=.59,wspace=.57)
    z=read('radio_act_inverse_profile')
    z=z[z['case']=='all']
    for ax,(name,col,mk,label),letter in zip([a,b],TASKS,'ab',strict=True):
        p=z[z.term==name].groupby('g',as_index=False).agg(
          value=('value','mean'),low=('low','min'),high=('high','max'))
        ax.axhline(0.,c=GREY,lw=.9)
        ax.axvline(0.,c=GREY,lw=.9)
        ax.fill_between(p.g,100.*p.low,100.*p.high,fc=col,alpha=.16)
        ax.plot(p.g,100.*p.value,c=col,lw=1.8,label=label)
        for value,color,ls,key in [(-.055126,BLUE,'--','S1'),(-.030846,GREY,':','S2')]:
            ax.axvline(value,c=color,lw=1.35,ls=ls,label=key)
        ax.set(xlim=(-.2,.12),ylim=(-16.,14.),xlabel='Trial log flux slope   [1 / deg²]',
               ylabel='Residual Q slope   [pp / deg²]')
        ax.set_title(letter+'   '+label+' at fixed spectrum',loc='left',pad=10)
        ax.legend(loc='upper right',fontsize=8.1,ncol=1,handlelength=1.55)
    u=read('radio_act_inverse_summary')
    def one(task,k):
        v=lookup(u,case=k,term=task).copy()
        if v.pieces!=1:
            raise ValueError('disjoint confidence set')
        v.value=v.root
        return v
    panel(c,dict(all='Both strips',south='South',north='North',original='Bright',compact='Compact'),
        one,'c   Equivalent shifts','Log flux slope   [1 / deg²]',1.)
    t=read('radio_act_identity_grid')
    panel(d,dict(flex_843='843',flex_887='887.5',flex='Difference',ratio='Radio ratio',
             residual='Remainder'),lambda task,k:spread(t[(t.task==task)&(t.term==k)]),
          'd   Same 5,245 positions','Log flux slope   [1 / deg²]',1.)
    save(fig,'radio_act_inverse')


if __name__=='__main__':
    phase()
    inverse()
