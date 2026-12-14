"""Z104. High-frequency coincidences and the microwave contrast outside AT20G."""
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals


def run():
    tab=read('racs_at20_main')
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.176,right=.966,top=.927,bottom=.085,hspace=.57,wspace=.64)
    for ax in [a,b,c,d]:
        ax.axvline(0.,color=GREY,lw=.85)
    for ax,title,rows in [
        (a,'a   20 GHz detections',[
            ('All matches','at20'),('Compact','compact'),('Below cut','diffuse'),
            ('No visibility','unknown'),('Steep, all','at20','steep'),('Steep, compact','compact','steep')]),
        (b,'b   Compactness checks',[
            ('Mean ≥ 0.86','compact'),('Min ≥ 0.86','minimum'),('Max ≥ 0.86','any_compact'),
            ('Low bound','lower'),('High bound','upper'),('≥ 50 mJy','f50_compact'),('≥ 100 mJy','f100_compact')]),
        (c,'c   Compact matches by design',[
            ('Finer bins','compact','flat','fine'),('Sky bins','compact','flat','location'),
            ('Beam','compact','flat','beam'),('Noise','compact','flat','noise'),
            ('Both','compact','flat','instrument'),('F < 40 mJy','compact','flat','faint'),
            ('F ≥ 40 mJy','compact','flat','bright')])]:
        for j,(_,key,*tags) in enumerate(rows):
            row=lookup(tab,area='radio',band=tags[0] if tags else 'flat',
                       case=tags[1] if len(tags)>1 else 'main',term=key)
            intervals(ax,row,TEAL if row.primary else BLUE,len(rows)-1-j)
        style(ax,[x[0] for x in rows],title,'Flag 1 less flag 0   [pp]')
    for j,area in enumerate(['north','south','spt']):
        for h,(key,label,col,mark) in enumerate([
              ('central','All',GREY,'o'),('central_compact','Compact',TEAL,'s'),
              ('central_absent','No AT20G',RUST,'^')]):
            row=lookup(tab,area=area,case='main',band='flat',term=key)
            intervals(d,row,col,2-j+.22*(1-h),1.,mark)
            if j==0:
                d.plot([],[],marker=mark,ls='none',color=col,label=label)
    style(d,['ACT north','ACT south','SPT'],'d   Microwave matches','Flag 1 less flag 0   [pp]')
    d.set_ylim(-.91,2.55)
    d.legend(loc='lower center',ncol=3,borderpad=.1,fontsize=8.7,handletextpad=.25,columnspacing=.9)
    save(fig,'racs_at20')


if __name__=='__main__':
    run()
