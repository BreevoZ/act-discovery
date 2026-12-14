"""Z66. Spatial origin of the radio-position aperture signal."""
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY
from .microwave_center_figures import canvas
from .registration_diagnostics import forest

SAMPLES=[('north','low','NVSS < 5',BLUE,'D'),
         ('north','bright','NVSS ≥ 50',TEAL,'o'),
         ('south','bright','SUMSS ≥ 50',RUST,'s')]


def sample(t,key,band,name):
    return t[(t.area==key)&(t.band==band)&(t['map']==name)&(t.cut=='main')]


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.133,right=.981,wspace=.52,hspace=.57)
    t=read('radio_shell_far')
    u=read('radio_shell_beam')
    for ax,name in [(a,'tsznull'),(b,'y4')]:
        ax.axhline(0.,lw=.85,c=GREY)
        ax.axvspan(4.,5.5,fc=GREY,alpha=.095)
        ax.axvline(2.1,lw=.9,ls='--',c=GREY)
        for area,k,label,col,m in SAMPLES:
            f=sample(t,area,k,name)
            z=f[f.term.str.fullmatch('r[0-9]{2}')].sort_values('lo')
            x=(z.lo.values+z.hi.values)/2.
            ax.fill_between(x,z.value-z.se*1.96,z.value+z.se*1.96,fc=col,alpha=.13)
            ax.plot(x,z.value,marker=m,ms=4.2,c=col,label=label,lw=1.35)
        ax.set(xlabel='Distance from component   [arcmin]',xlim=(0,5.5))
    a.legend(fontsize=8.4,loc='upper right',ncol=2,columnspacing=1.,handlelength=1.4)
    a.set_title('a   Temperature by flux in mJy',loc='left',pad=10)
    a.set_ylabel('Relative to 4–5.5′   [μK]')
    b.set_ylabel('Relative to 4–5.5′   [10⁻⁶]')
    b.set_title('b   Compton y on the same sky',loc='left',pad=10)
    b.legend(fontsize=8.7,loc='lower right')
    test=read('radio_shell_test')
    rows=[]
    for key,k in [('nvss_faint','Faint'),('nvss_bright','Bright'),('sumss_bright','South')]:
        for term,lab,col in [('disk_far','disk',TEAL),('ring_far','ring',RUST)]:
            r=test[test['sample']==key+'_'+term].iloc[0]
            rows.append((k+' '+lab,r.value,r.se,col))
    forest(c,rows,'c   Contributions relative to outer sky','Paired temperature   [μK]',1.)
    d.axhline(0.,lw=.8,c=GREY)
    d.axvline(1.6,lw=.9,ls='--',c=GREY)
    for area,k,label,col,m in SAMPLES:
        h=sample(u,area,k,'tsznull')
        d.errorbar(h.width,h.value,yerr=1.96*h.se,fmt=m+'-',c=col,label=label,capsize=1.8,
                   ms=4.2,lw=1.35)
    d.set(xlabel='Trial Gaussian FWHM   [arcmin]',ylabel='Observed − predicted at 1.2′   [μK]',
          xticks=[1.2,1.6,2.,2.4,3.])
    d.set_title('d   Predicting from 2.1′ temperature',loc='left',pad=10)
    d.legend(fontsize=8.5,loc='upper right',handlelength=1.4)
    save(fig,'radio_shell')


if __name__=='__main__':
    run()
