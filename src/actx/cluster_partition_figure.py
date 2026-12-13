"""Z11c. Additive contributions and refits answer different questions."""
import matplotlib.pyplot as plt
from .completeness_figures import read,lookup,styling,legend,whisker,save,BLUE,TEAL,RUST,GREY,INK
from .coherence_figures import KEY


def main():
    q=read('cluster_partition_parts').query("tag=='cmass'")
    d=read('cluster_partition_fits').query("quantity=='slope'")
    fig,(a,b)=plt.subplots(1,2,figsize=(11.3,4.92))
    fig.subplots_adjust(left=.155,right=.983,top=.81,bottom=.14,wspace=.61)
    ticks=[6.,4.5,3.,1.5,0.]
    names=['0–10′','10–20′','Beyond 20′','All within 20′','All positions']
    for y,group in zip(ticks,['inside','annulus','beyond','near','all']):
        if group=='all':
            f=1.
            row=lookup(d,tag='cmass',selection='all')
        else:
            f=lookup(q,group=group,quantity='fraction').value
            row=lookup(q,group=group,quantity='contribution')
        whisker(a,y,row,BLUE,'o',1000.)
        a.text(43.,y,f'{100*f:.1f}%',ha='right',va='center',fontsize=9,color=INK)
    styling(a,ticks,names,r'Contribution to $10^9 b_y$','a   CMASS by cluster distance')
    a.text(43.,6.49,'Position share',color=INK,ha='right',fontsize=9)
    a.axhline(2.25,color=GREY,lw=.8,alpha=.32)
    a.axhline(.75,color=GREY,lw=.8,alpha=.32)
    a.set_xlim(-2.,43.7)
    for tag,(_,color,sym),dy in zip(['cmass','low_far','high_far'],KEY,[.34,0.,-.34]):
        for y,selection in zip(ticks,['all','outside10','outside20','outside30','outside_snr8']):
            v=lookup(d,tag=tag,selection=selection)
            whisker(b,y+dy,v,color,sym,1000.)
    b.axhspan(2.44,3.56,zorder=-9,color=BLUE,alpha=.055,lw=0)
    b.axhline(.75,color=GREY,lw=.8,alpha=.32)
    styling(b,ticks,['No cut','Outside 10′','Outside 20′','Outside 30′','S/N ≥ 8, 20′'],
            r'Refitted slope  $10^9 b_y$','b   Remove positions and refit')
    b.set_xlim(-18,43)
    legend(fig,KEY,top=1.)
    save(fig,'cluster_partition')


if __name__=='__main__':
    main()
