"""Z89. Same-field radio distances and error distributions."""
import numpy as np
from matplotlib.patches import Patch
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals

SAMPLES=[('south','ACT south',TEAL,'o'),('north','ACT north',RUST,'s'),('spt','SPT',BLUE,'D')]


def rows(ax,tab,title,labels,term=None):
    ax.axvline(0.,c=GREY,lw=.9)
    for i,key in enumerate(labels):
        for j,(sample,label,color,mark) in enumerate(SAMPLES):
            row=lookup(tab,target=sample,case=key if term else 'main',term=term or key)
            intervals(ax,row,color,len(labels)-1-i+.23-.23*j,1.,mark)
    style(ax,list(labels.values()),title,'Difference   [natural log units]')


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.135,right=.971,top=.885,hspace=.64,wspace=.58)
    main=read('racs_dispersion_main')
    rows(a,main,'a   Pairs from the same two fields',
          dict(ec='Event–other',cc='Other–other',gap='Excess',peak='Peak excess',signed='Signed'))
    rows(b,main,'b   Excess under tighter selection',
          dict(fine='Finer bins',bright='≥40 mJy',compact='Shape',precise='Precision',interior='Inner field'),
          term='gap')
    z=read('racs_dispersion_stress')
    c.axvline(0.,c=GREY,lw=.9)
    modes={'fit':'Fit errors','shared':'Shared','radial':'Radial','archive':'Independent','control':'Control fit'}
    for i,mode in enumerate(modes):
        for j,(sample,label,col,marker) in enumerate(SAMPLES):
            v=lookup(z,model=mode,target=sample,term='gap')
            y=len(modes)-1-i+.23-.23*j
            c.hlines(y,v.q01,v.q99,color=col,lw=1.6)
            c.plot(v['mean'],y,marker,color=col,ms=4.8)
            c.plot(v.observed,y,marker,mfc='white',mec=col,ms=4.9)
    style(c,list(modes.values()),'c   Simulated excess and data (open)','Mean separation excess   [log units]')
    x=np.arange(3)
    for i,(sample,label,col,mark) in enumerate(SAMPLES):
        row=lookup(z,target=sample,model='equivalent',term='cc_tail')
        d.bar(i-.17,row.observed*100.,.31,color=col)
        d.bar(i+.17,row['mean']*100.,.31,ec=col,fc='none',lw=1.4)
        d.vlines(i+.17,row.q01*100.,row.q99*100.,color=col,lw=1.4)
    d.set(ylabel='Other pairs above 0.20   [%]',xticks=x,xticklabels=[z[1] for z in SAMPLES],ylim=(0.,7.8))
    d.legend(handles=[Patch(fc=GREY,label='Observed'),Patch(ec=GREY,fc='none',label='Gaussian fit')],
          loc='upper center',ncol=2,fontsize=8.5)
    d.set_title('d   Tail missed by the fitted model',loc='left',pad=10)
    legend(fig,[r[1:] for r in SAMPLES])
    save(fig,'racs_dispersion')


if __name__=='__main__':
    run()
