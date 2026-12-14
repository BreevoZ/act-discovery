"""Z122. Cost of a response constraint and tests away from the assumed model."""
import numpy as np
from .act_filter_figures import canvas,read,save,lookup,AREAS,LABELS,BLUE,GREY,RUST,TEAL,INK


def run():
    fig,(a,b,c,d)=canvas()
    fig.set_size_inches(11.65,7.95)
    fig.subplots_adjust(left=.106,right=.976,hspace=.52,wspace=.425)
    s=read('act_filter_robust_signal')
    z=s[(s.area=='north')&(s['case']=='edge')&(s.layer=='tsznull')&s.value.between(12500,20000)]
    a.axvspan(13.6,18.7,color=GREY,alpha=.12,lw=0)
    a.axhline(5.,color=INK,lw=.95,ls=':')
    for m,col,lab,ls in [('free',RUST,'Free','--'),('scale',GREY,'Scaled','-.'),
                         ('robust',TEAL,'Constrained','-')]:
        v=z[z.method==m]
        a.plot(v.value/1000.,100.*v.worst,color=col,label=lab,lw=1.8,ls=ls)
    a.set(xlabel='Sharp edge multipole   [thousands]',ylabel='Largest response error   [%]',
          xlim=(12.5,20.),ylim=(-.4,19.8),xticks=[13,14,15,16,17,18,19,20])
    a.legend(loc='upper right',fontsize=9)
    a.set_title('a   Temperature on the northern sky',loc='left',pad=10)
    main=read('act_filter_robust_main')
    b.axvline(1.,c=GREY,lw=1.,ls='--')
    for j,(area,lab,col,mark) in enumerate(AREAS):
        for i,(layer,_,_) in enumerate(LABELS):
            v=lookup(main,area=area,layer=layer,method='robust')
            y=3-i+.15-.3*j
            b.plot([v.ratio,v.upper],[y,y],c=col,lw=1.35)
            b.plot(v.ratio,y,color=col,marker=mark,ms=5.4,label=lab if i==0 else None)
            b.plot(v.upper,y,marker='|',ms=10,mew=1.4,c=col)
    b.set_yticks(np.arange(4)[::-1],[k[1] for k in LABELS])
    b.tick_params(axis='y',length=0)
    b.spines['left'].set_visible(False)
    b.set(xlim=(.52,1.045),ylim=(-.56,3.55),xlabel='Power ratio and conservative upper limit')
    b.legend(loc='lower left',fontsize=9)
    b.set_title('b   From observed power to an upper limit',loc='left',pad=10)
    t=read('act_filter_robust_phase')
    for j,(area,lab,col,mark) in enumerate(AREAS):
        for k,method in enumerate(['free','scale','robust','disk']):
            x=lookup(t,area=area,method=method,taps=16).fraction*100.
            y=3.-k+.14-.28*j
            c.plot([.5,x],[y,y],color=col,lw=1.,alpha=.6)
            c.plot(x,y,color=col,marker=mark,ms=5.,label=lab if k==0 else None)
    c.set_yticks(np.arange(4)[::-1],['Free','Scaled','Constrained','Aperture'])
    c.tick_params(axis='y',length=0)
    c.spines['left'].set_visible(False)
    c.set(xscale='log',xlim=(.5,103.),ylim=(-.5,3.55),xlabel='Share of power from grid shifts   [%]')
    c.set_xticks([.5,1,2,5,10,20,50,100],['0.5','1','2','5','10','20','50','100'])
    c.minorticks_off()
    c.legend(loc='lower right',fontsize=9)
    c.set_title('c   Fixed sky on the triple map',loc='left',pad=10)
    d.axhline(1.,c=GREY,lw=.9,ls='--')
    d.axvline(1.,c=GREY,lw=.9,ls=':')
    for layer,label,color in LABELS:
        v=s[(s.area=='north')&(s['case']=='width')&(s.layer==layer)&
           (s.method=='robust')&s.value.between(.9,3.)]
        d.plot(v.value,v.ratio,c=color,lw=1.65,label=label,marker='o',ms=3.3)
    d.set(xlabel='Gaussian FWHM  /  1.6′',ylabel='Calibrated power ratio',
          xlim=(.85,3.05),ylim=(.52,1.31))
    d.legend(loc='lower right',ncol=2,fontsize=8.2,columnspacing=1.15)
    d.set_title('d   Sensitivity to source size in the north',loc='left',pad=10)
    save(fig,'act_filter_robust')


if __name__=='__main__':
    run()
