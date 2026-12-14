"""Z103. Frozen southern forecast calibration, held-out gains and screening budgets."""
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals


def run():
    v=read('racs_boundary_transfer_main')
    q=read('racs_boundary_transfer_calibration')
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.155,right=.965,top=.87,hspace=.64,wspace=.59)
    groups=[('south','ACT south',TEAL,'o'),('spt','SPT synchrotron',RUST,'s')]
    for j,(area,lab,col,mark) in enumerate(groups):
        sub=q[(q.model=='size')&(q.area==area)&(q.band=='flat')]
        a.plot(sub['mean'],sub.rate,ls='-',marker=mark,c=col,lw=1.4,ms=4.8)
        for h,band in enumerate(['flat','steep','all']):
            row=lookup(v,case='main',model='size',base='base',score='log',area=area,band=band)
            intervals(b,row,col,2-h+.14-.28*j,1.,mark)
        for h,case in enumerate(['flex','linear','raw','shape','extended']):
            row=lookup(v,case=case,model='size',base='base',score='log',area=area,band='flat')
            intervals(c,row,col,4-h+.14-.28*j,1.,mark)
        for h,share in enumerate(['05','10','20','40']):
            row=lookup(v,case='main',model='size',base='base',score='precision'+share,area=area,band='flat')
            intervals(d,row,col,3-h+.14-.28*j,1.,mark)
    a.plot([0.,1.],[0.,1.],ls='--',lw=1.,c=GREY)
    a.set(xlabel='Forecast probability',ylabel='Fraction matched',xlim=(0.,1.),ylim=(0.,1.))
    a.set_title('a   Calibration in flat spectra',loc='left',pad=10)
    for ax in [b,c,d]:
        ax.axvline(0.,color=GREY,lw=.85)
    style(b,['Flat','Steep','Together'],'b   Log loss reduction','Log gain   [10⁻³ nat]')
    style(c,['Flexible','Linear size','Raw ratio','More controls','+ axis'],
          'c   Flat spectrum checks','Log gain   [10⁻³ nat]')
    style(d,['Top 5%','Top 10%','Top 20%','Top 40%'],'d   Fixed screening budget','Precision gain   [pp]')
    legend(fig,[g[1:] for g in groups])
    save(fig,'racs_width_transfer')


if __name__=='__main__':
    run()
