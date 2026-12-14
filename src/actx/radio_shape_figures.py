"""Z66b. Trough intervals and geographic and model checks."""
import numpy as np
from .completeness_figures import read,save,GREY,TEAL,RUST,BLUE,lookup
from .microwave_center_figures import canvas

SAMPLE=[('nvss_faint','Faint NVSS',BLUE,'D'),('nvss_bright','Bright NVSS',TEAL,'o'),
        ('sumss_bright','Bright SUMSS',RUST,'s')]


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.105,wspace=.45,hspace=.6)
    t=read('radio_shape_main')
    p=read('radio_shape_pairs')
    sims=read('radio_shape_calibration')
    q=t[(t.family==165)&(t['case']=='paired')]
    a.axhline(0.,lw=.9,color=GREY)
    for j,(name,lab,col,m) in enumerate(SAMPLE):
        u=p[(p.family==165)&(p['sample']==name)&(p['case']=='paired')]
        t1=lookup(u,i=0,j=1)
        t2=lookup(u,i=1,j=5)
        f=np.array([-t1.value,t2.value])
        e=np.array([f-[-t1.upper,t2.lower],[-t1.lower,t2.upper]-f])
        a.errorbar(np.arange(2)+(j-1)*.18,f,yerr=e,fmt=m,ms=5,c=col,capsize=2.2,label=lab)
        v=q[q['sample']==name]
        c.plot(np.arange(len(v)),v.lo_depth,marker=m,ms=4.6,lw=1.25,c=col,label=lab)
    a.set(xlim=(-.45,1.46),ylim=(-1.85,4.),xticks=[0,1],xticklabels=['Inner − trough','Outer − trough'],
          ylabel='Temperature difference   [μK]')
    a.legend(ncol=2,loc='upper left',fontsize=8.55,handlelength=.9,columnspacing=.9)
    a.set_title('a   Simultaneous intervals',loc='left',pad=10)
    cuts=['paired','on','ref','stable']
    for j,(name,lab,col,m) in enumerate(SAMPLE[1:]):
        v=t[(t.width==6)&(t.family==165)&(t['sample']==name)]
        r=[lookup(v,case=kind) for kind in cuts]
        dep=np.array([h.depth for h in r])
        error=np.array([dep-[h.lo_depth for h in r],[h.hi_depth for h in r]-dep])
        b.errorbar(np.arange(len(cuts))+(j-.5)*.26,dep,yerr=error,fmt=m,c=col,
                  ms=5,capsize=2.3,label=lab)
    b.set(xticks=np.arange(len(cuts)),xticklabels=['Paired','Target','Control','Restricted'],
          xlim=(-.53,3.56),ylim=(-.12,4.25),ylabel='Deepest interior trough   [μK]')
    b.axhline(0.,color=GREY,lw=.9)
    b.legend(ncol=2,loc='upper left',fontsize=8.7,handlelength=1.,columnspacing=1.35)
    b.set_title('b   Search over all radial triples',loc='left',pad=10)
    c.set(xticks=np.arange(7),xticklabels=['6/0','12/0','12/6','18/0','18/9','24/0','24/12'],
          xlabel='Sky block width / offset   [deg]',ylabel='Trough lower bound   [μK]',ylim=(-.05,1.42))
    c.legend(fontsize=8.55,loc='upper left',ncol=2,columnspacing=1.,handlelength=1.25)
    c.set_title('c   Geographic sensitivity',loc='left',pad=10)
    for j,(name,lab,col,m) in enumerate(SAMPLE):
        u=sims[sims['sample']==name]
        d.bar(np.arange(len(u))+(j-1)*.245,100.*u.any_rate,width=.225,color=col,label=lab)
    d.axhline(5./3.,ls='--',lw=1.,color=GREY)
    d.legend(ncol=1,fontsize=8.4,loc='upper left')
    d.set(xticks=np.arange(5),xticklabels=['Orbit','Gaussian','Skew','15%','40%'],
          ylabel='Any false contrast   [%]',xlabel='Null model or shared variance')
    d.set_title('d   Failure under shared sky noise',loc='left',pad=10)
    save(fig,'radio_shape')


if __name__=='__main__':
    run()
