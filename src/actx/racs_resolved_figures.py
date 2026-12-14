"""Z98. Resolved-source contrasts, spectral slopes and out-of-region prediction."""
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals


def contrasts():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.16,right=.968,wspace=.6,hspace=.62)
    v=read('racs_resolved_main')
    steps=['unadjusted','bins','flux','epoch','morph','prior','full']
    labels=['Marginal','+ cells','+ flux','+ change','+ morphology','+ spectrum','+ beam']
    for ax,target,term,title,unit in [
            (a,'mask','site','a   ACT center matches','Excess difference   [pp]'),
            (b,'survivor','y4','b   Surviving positions','Paired y difference   [10⁻⁶]')]:
        for h,step in enumerate(steps):
            row=lookup(v,case='main',target=target,step=step,outcome=term)
            intervals(ax,row,TEAL if h==6 else RUST if h==5 else BLUE,6-h)
        style(ax,labels,title,unit)
    masks=[('main','site_on','On source'),('main','site_off','At 24′'),('main','match20','20″ match'),
           ('field','site','By field'),('spectral','site','Color bins'),('size','site','+ fitted size'),
           ('old_only','site','Older color')]
    surv=[('main','y4_on','On source'),('main','y4_off','At 12′'),('ref24','y4','24′ controls'),
          ('field','y4','By field'),('no_cluster','y4','Cluster cut'),('clear6','y4','6′ clear'),
          ('clear10','y4','10′ clear')]
    for ax,target,entries,title,unit in [(c,'mask',masks,'c   Selection checks','Difference   [pp]'),
                      (d,'survivor',surv,'d   Map checks','Difference in y   [10⁻⁶]')]:
        for h,(case,term,_) in enumerate(entries):
            row=lookup(v,case=case,target=target,step='full',outcome=term)
            intervals(ax,row,RUST if h==1 else BLUE,6-h)
        style(ax,[s[-1] for s in entries],title,unit)
    for ax in [a,b,c,d]:
        ax.axvline(0.,color=GREY,lw=.8)
    save(fig,'racs_resolved')


def transfer():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.151,right=.971,top=.864,wspace=.61,hspace=.63)
    v=read('racs_resolved_transfer_main')
    layers=[('low','Fixed 887.5 MHz or single 887.5 MHz baseline',TEAL,'o'),
            ('high','Fixed 1400 MHz or single 1400 MHz baseline',RUST,'s')]
    groups=['unresolved','resolved','difference']
    for j,(ref,_,color,mk) in enumerate(layers):
        for ax,target,outcome in [(a,'mask','site'),(b,'survivor','y4')]:
            for h,group in enumerate(groups):
                row=lookup(v,test='slope',case='main',target=target,reference=ref,
                           group=group,outcome=outcome)
                intervals(ax,row,color,2-h+.145-.29*j,1.,mk)
        for h,case in enumerate(['main','contiguous','linear']):
            row=lookup(v,test='error',case=case,reference=ref,group='resolved',
                        model='both',outcome='y4')
            intervals(c,row,color,2-h+.145-.29*j,1.,mk)
    for h,group in enumerate(['unresolved','resolved','pooled']):
        row=lookup(v,test='error',case='main',reference='pool',group=group,
                   model='both',outcome='y4')
        intervals(d,row,BLUE,2-h,1.,'D')
    names=['Flag 0','Flag 1','Flag 1 − 0']
    style(a,names,'a   ACT selection slope','Excess per index unit   [pp]')
    style(b,names,'b   Residual slope','Paired y per index unit   [10⁻⁶]')
    style(c,['Main','Contiguous','Linear'],'c   Two bands in flag 1','MSE reduction   [10⁻¹²]')
    style(d,['Flag 0','Flag 1','Together'],'d   Separate vs pooled fits','MSE reduction   [10⁻¹²]')
    for ax in [a,b,c,d]:
        ax.axvline(0.,color=GREY,lw=.8)
    legend(fig,[j[1:] for j in layers])
    save(fig,'racs_resolved_transfer')


if __name__=='__main__':
    contrasts()
    transfer()
