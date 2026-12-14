"""Z117. Held-out power, cost of a prescribed beam slope and mismatch examples."""
import numpy as np
from .microwave_center_figures import canvas
from .completeness_figures import read,save,lookup,BLUE,TEAL,RUST,GREY,INK

LABELS=[('y4','Standard y',BLUE),('tsznull','Temperature',RUST),
        ('cib4','CIB removed',TEAL),('triple','Triple',INK)]
AREAS=[('north','North',BLUE,'o'),('south','South',RUST,'D')]


def run():
    fig,(a,b,c,d)=canvas()
    fig.set_size_inches(11.8,7.8)
    fig.subplots_adjust(left=.137,right=.972,wspace=.43,hspace=.49)
    main=read('act_filter_main')
    white=read('act_filter_white')
    fold=read('act_filter_fold')
    resp=read('act_filter_response')
    for j,(area,name,color,mark) in enumerate(AREAS):
        for i,(layer,_,_) in enumerate(LABELS[:2]):
            p=lookup(main,area=area,layer=layer,case='main',method='match21')
            w=lookup(white,area=area,layer=layer,comparison='white_ap21')
            for k,v in enumerate([p,w]):
                x=v.ratio
                a.errorbar(x,3.14-2*i-k-.28*j,xerr=[[x-v.low],[v.high-x]],
                        fmt=mark,c=color,ms=5.,capsize=2,label=name if i+k==0 else None)
    a.set_yticks([3,2,1,0],['y    Fitted','White','T    Fitted','White'])
    a.set(xlim=(.39,1.04),ylim=(-.56,4.17),xlabel='Held-out power  /  aperture power')
    a.axvline(1.,color=GREY,lw=.9,ls='--')
    a.tick_params(axis='y',length=0)
    a.spines['left'].set_visible(False)
    a.legend(ncol=2,loc='upper left',fontsize=9)
    a.axhline(1.5,lw=.6,c=GREY,alpha=.45)
    a.set_title('a   Same local response as the 2.1′ aperture',loc='left',pad=9)
    grid=np.linspace(-3.25,.35,200)
    for layer,label,col in LABELS[:2]:
        sel=fold[fold.layer.eq(layer)]
        for j,(area,*_) in enumerate(AREAS):
            z=sel[sel.area.eq(area)]
            q=(z.curvature/z.minimum).values
            y=1.+q[:,None]*(grid-z.dstar.values[:,None])**2
            b.plot(grid,y.mean(axis=0),color=col,label=label if j==0 else None,
                ls=['-','--'][j],lw=1.8)
    b.axvspan(-.199,-.123,color=GREY,alpha=.18)
    b.set(xlim=(-3.25,.35),ylim=(.85,3.8),xlabel='Response to log beam width',
          ylabel='Training power  /  minimum')
    b.set_title('b   Cost of constraining the beam slope',loc='left',pad=9)
    b.legend(loc='upper center',fontsize=9)
    tab=resp[resp.area.eq('north')]
    for key,layer,label,col,ls in [('ap21','y4','2.1′ disk and ring',GREY,'--')]+[
                   ('match21',l,y,k,'-') for l,y,k in LABELS]:
        z=tab[tab.method.eq(key)&tab.layer.eq(layer)]
        for ax,kind in [(c,'width'),(d,'circle')]:
            q=z[z.kind.eq(kind)]
            if ax is c:
                q=q[q.param.between(.8,3.)]
            ax.plot(q.param,q['mean'],ls=ls,color=col,label=label,marker='o',ms=3.1,lw=1.55)
    c.set(xlim=(.77,3.05),ylim=(-.05,1.09),xlabel='Injected FWHM  /  1.6′',
          ylabel='Response at fixed total flux')
    c.set_title('c   Varying the injected Gaussian width',loc='left',pad=9)
    d.axhline(0.,color=GREY,lw=.7)
    d.set(xlim=(0.,3.05),xlabel='Displacement   [arcmin]',ylabel='Azimuthal mean response')
    d.set_title('d   Moving a nominal Gaussian off center',loc='left',pad=9)
    c.legend(loc='upper right',fontsize=8.5)
    save(fig,'act_filter')


if __name__=='__main__':
    run()
