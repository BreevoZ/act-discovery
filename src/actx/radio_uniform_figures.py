"""Z63. Vetoes on two separate areas and on an identical set of positions."""
import numpy as np
from .completeness_figures import read,save,lookup,TEAL,RUST,BLUE,GREY
from .microwave_center_figures import canvas
from .radio_cluster_figures import pair

SETS=[('south','SUMSS south',TEAL,'o',-.08),('north','NVSS north',RUST,'s',.08)]
OP=['D_change','A_change','joint_change']
LAB=['Disk','Ring','Union']
Y='Change in y   [10⁻⁹]'


def draw(ax,x,rows,col,mark,lab,off=0.,connect=False):
    v=np.array([q.value for q in rows])*1000.
    dy=np.array([q.se for q in rows])*1960.
    ax.errorbar(np.array(x)+off,v,yerr=dy,marker=mark,ls='-' if connect else 'none',
            ms=5.,color=col,capsize=2,lw=1.4,label=lab)


def panel(ax,title,xticks,labels,xlab,ylab=Y):
    ax.axhline(0.,lw=.85,color=GREY,zorder=-2)
    ax.set(xticks=xticks,xticklabels=labels,xlabel=xlab,ylabel=ylab)
    ax.set_title(title,loc='left',pad=10)


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.117,wspace=.51,hspace=.56)
    t=read('radio_uniform_profile')
    q=t[(t['map']=='y4')&(t.field=='ap')]
    x=np.arange(len(OP))
    for name,lab,col,mark,off in SETS:
        points=[lookup(q,case='main',area=name,stage=k) for k in OP]
        draw(a,x,points,col,mark,lab,off)
    panel(a,'a   Disjoint sky, uniform centers',x,LAB,'Additional radio veto')
    a.set(xlim=(-.42,2.42),ylim=(-23,34))
    a.legend(loc='upper right')
    for case,lab,col,mark,off in [('first','First',TEAL,'o',-.16),('second','Second',BLUE,'s',0.),
                                  ('shifted','12′ shift',RUST,'D',.16)]:
        points=[lookup(q,case=case,area='south',stage=k) for k in OP]
        draw(b,x,points,col,mark,lab,off)
    panel(b,'b   Two scrambles and shifted SUMSS',x,LAB,'Additional radio veto')
    b.set(xlim=(-.48,2.48),ylim=(-16,24))
    b.legend(loc='upper right')
    lim=[5,10,15,20,50,100]
    for name,lab,col,mark,off in SETS:
        values=[lookup(q,case='flux'+str(k),area=name,stage='exchange') for k in lim]
        draw(c,lim,values,col,mark,lab,connect=True)
    c.set_xscale('log')
    panel(c,'c   Dependence on the flux threshold',lim,lim,'Integrated flux cut   [mJy]',
          'Disk veto − ring veto   [10⁻⁹]')
    c.minorticks_off()
    c.set(ylim=(-1.,39.))
    c.legend(loc='upper right')
    def val(cat,tag,stage):
        row=lookup(q,area='strip',case=cat+'_'+tag,stage=stage)
        return row.value,row.se
    entries=[(tag,k) for tag in ['full','flux20'] for k in ['D_change','A_change','exchange']]
    labels=['Disk','Ring','Difference','Disk, ≥20','Ring, ≥20','Diff., ≥20']
    pair(d,labels,*[[val(cat,tag,k) for tag,k in entries] for cat in ['SUMSS','NVSS']],
            'd   Same positions in the overlap strip',Y,['SUMSS','NVSS'])
    save(fig,'radio_uniform')


if __name__=='__main__':
    run()
