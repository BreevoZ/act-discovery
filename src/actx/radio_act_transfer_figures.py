"""Z84. Joint uncertainty of calibration and out-of-strip prediction."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas
from .radio_act_phase_figures import spread,style,intervals,panel,TASKS


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.15,right=.976,hspace=.60,wspace=.60)
    r=read('radio_act_transfer_radio')
    z=dict(sumss='SUMSS',peak='Peak',size='Total / peak',nvss='NVSS',paired='Paired')
    a.axvline(0.,c=GREY,lw=.8)
    for i,k in enumerate(z):
        row=spread(r[r.term==k])
        intervals(a,row,BLUE if k in ['sumss','paired'] else GREY,4-i,100.)
    style(a,list(z.values()),'a   Radio offset between strips','North − south log ratio   [×100]')
    t=read('radio_act_transfer_main')
    colors=[('raw',GREY,'D','Raw'),('sumss',BLUE,'o','Shifted')]
    b.axvline(0.,c=GREY,lw=.8)
    idx=0
    for task,_,_,_ in TASKS:
        for side in ['south','north']:
            for j,(case,col,mk,_) in enumerate(colors):
                row=lookup(t,task=task,section=side,case=case,metric='error')
                intervals(b,row,col,3-idx+.15-.30*j,100.,mk)
            idx+=1
    style(b,['Center S','Center N','Reject S','Reject N'],'b   Mean error on the test strip',
           'Predicted − observed   [pp]')
    for k,col,mk,name in colors:
        b.plot([],[],color=col,marker=mk,ls='none',label=name)
    b.legend(loc='lower left',fontsize=8.1,columnspacing=.45,ncol=2,handletextpad=.12,
             bbox_to_anchor=(-.06,-.03))
    keys=dict(sumss='Total',peak='Peak',paired='Paired',joint='With Q',hold='Held RA',reverse='Reverse')
    panel(c,keys,lambda task,k:lookup(t,task=task,section='all',case=k,metric='log'),
        'c   Predictive gain and checks','Log gain per source   [×1000]',1000.)
    v=read('radio_act_transfer_mean')
    d.axhline(0.,c=GREY,lw=.8)
    for j,(task,col,mk,label) in enumerate(TASKS):
        vals=[lookup(v,task=task,section='fold'+str(k),case='sumss').log for k in range(5)]
        x=np.arange(5)+.18*j-.09
        y=np.array(vals)*1000.
        d.vlines(x,0.,y,colors=col,lw=1.7)
        d.plot(x,y,ls='none',marker=mk,c=col,label=label,ms=5.)
    d.set(xticks=np.arange(5),ylim=(-.43,11.9),xlabel='Withheld radio fold',
         ylabel='Log gain per source   [×1000]')
    d.legend(loc='upper right',fontsize=8.6,ncol=2,columnspacing=.48,handletextpad=.15)
    d.set_title('d   Variation across folds',loc='left',pad=10)
    save(fig,'radio_act_transfer')


if __name__=='__main__':
    run()
