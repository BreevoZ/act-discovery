"""Z65. Brightness response, retention and aperture dependence."""
from . import radio_direct as a
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY
from .microwave_center_figures import canvas

SURVEYS=[('north','NVSS',TEAL,'o'),('south','SUMSS',RUST,'s')]


def run():
    fig,(p,q,r,s)=canvas()
    fig.subplots_adjust(left=.102,wspace=.43,hspace=.56)
    flow=read('radio_direct_flow')
    data=read('radio_direct_profile')
    profile=data[data.band.isin(a.BANDS)]
    for key,label,color,marker in SURVEYS:
        t=flow[(flow.area==key)&(flow.F>0)]
        h=profile[(profile.area==key)&(profile['map']=='tsznull')&(profile.radius==2.1)]
        x=h.median_flux.values
        p.plot(x,100.*t.main/t.F,marker=marker,c=color,label=label,lw=1.55,ms=5)
        for ax,name in [(q,'tsznull'),(r,'y4')]:
            sub=profile[(profile.area==key)&(profile['map']==name)&
                        (profile.radius==2.1)&(profile.n>500)]
            ax.errorbar(sub.median_flux,sub.value,yerr=1.96*sub.se,fmt=marker+'-',c=color,
                   label=label,ms=4.8,lw=1.35,capsize=2.)
    for ax in [q,r,s]:
        ax.axhline(0.,color=GREY,lw=.9)
    for ax in [p,q,r]:
        ax.set_xscale('log')
        ax.set_xlabel('Median catalog flux density   [mJy]')
    p.set_ylabel('Retained in footprint   [%]')
    p.set(ylim=(0,100))
    p.legend(loc='lower left')
    p.set_title('a   Retention after masks and controls',loc='left',pad=10)
    for ax in (q,r):
        ax.set_xlim(2.4,420.)
        ax.legend(loc='lower left')
    q.set_title('b   Temperature at 2.1′',loc='left',pad=10)
    q.set_ylabel('Paired temperature   [μK]')
    r.set_title('c   Compton y at 2.1′',loc='left',pad=10)
    r.set_ylabel('Paired y   [10⁻⁶]')
    for key,band,label,col,m,dx in [('north','low','NVSS < 5',BLUE,'D',-.026),
               ('north','bright','NVSS ≥ 50',TEAL,'o',0.),
               ('south','bright','SUMSS ≥ 50',RUST,'s',.026)]:
        t=data[(data.area==key)&(data.band==band)&(data['map']=='tsznull')]
        s.errorbar(t.radius+dx,t.value,yerr=1.96*t.se,fmt=m+'-',label=label,c=col,
                ms=4.8,lw=1.35,capsize=2.)
    s.set(xticks=[1.2,2.1,2.4],xlim=(1.05,2.54),ylim=(-1.91,1.65),
          ylabel='Paired temperature   [μK]',xlabel='Aperture radius   [arcmin]')
    s.legend(loc='lower left',fontsize=8.9,handlelength=1.25)
    s.set_title('d   Scale dependence by flux in mJy',loc='left',pad=10)
    save(fig,'radio_direct')


if __name__=='__main__':
    run()
