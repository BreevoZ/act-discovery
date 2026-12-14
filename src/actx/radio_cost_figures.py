"""Z70 and Z71. Stack constraints and out-of-region errors."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas

BINS=['5_10','10_20','20_50']
SCALES=['main','outer']
TICKS=['5–10','10–20','20–50']


def interval(ax,x,r,c):
    ax.errorbar(r.value,x,xerr=[[r.value-r.low],[r.high-r.value]],
                fmt='o',ms=5.,lw=1.55,color=c,capsize=2.)


def style(ax,ticks,labels,title,xlab):
    ax.set_yticks(ticks,labels,fontsize=9.2)
    ax.tick_params(axis='y',length=0)
    ax.spines['left'].set_visible(False)
    ax.set_title(title,loc='left',pad=10)
    ax.set_xlabel(xlab)


def costs():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.129,right=.971,bottom=.10,wspace=.49,hspace=.55)
    order=['bright_only','half','both','only_Y','only_B']
    labels=['Bright only','Halfway','Both','Y changes','B changes']
    t=read('radio_cost_loss')
    v=read('radio_cost_cost')
    pos=np.arange(len(labels))[::-1]
    for i,k in enumerate(order):
        r=lookup(t,case='main',width=6,term='main',model=k)
        y=v[(v['case']=='main')&(v.term=='main')&(v.model==k)]
        a.plot(y.extra.median(),pos[i]+.12,c=GREY,marker='D',ms=4.8,
               label='Training median' if i==0 else None)
        a.errorbar(r.extra,pos[i]-.12,xerr=1.96*r.extra_se,fmt='o',
                   color=TEAL,ms=5.,capsize=2.,label='Held out' if i==0 else None)
    a.axvline(0.,lw=.9,c=GREY)
    a.set(xlim=(-.08,2.6),ylim=(-.58,4.6))
    style(a,pos,labels,'a   Cost at control positions','Increase in 2.1′ RMS   [μK]')
    a.legend(loc='upper right',fontsize=8.65)
    tests=read('radio_cost_test')
    t=read('radio_cost_main')
    for ax,term,title in [(b,'main','b   Withheld flux bins at 2.1′'),
                          (c,'outer','c   Withheld outer contrasts')]:
        ax.axvline(0.,lw=.9,c=GREY)
        ax.axvspan(-.10,.10,fc=GREY,alpha=.10)
        for i,band in enumerate(BINS):
            y=2-i
            h=lookup(t,case='main',band=band,term=term,model='unconstrained')
            ax.errorbar(h.value,y+.11,xerr=1.96*h.se,fmt='s',color=BLUE,ms=4.6,capsize=2.)
            interval(ax,y-.11,lookup(tests,band=band,term=term),TEAL)
        ax.set(ylim=(-.52,2.52))
        style(ax,[2,1,0],TICKS,title,'Observed − predicted   [μK]')
    d.axhline(0.,lw=.9,c=GREY)
    for key,lab,col,marker,dx in [('north','North from south',RUST,'o',-.06),
                                  ('south','South from north',TEAL,'s',.06)]:
        v=[lookup(t,case=key,band=q,model='both',term='main') for q in BINS]
        d.errorbar(np.arange(3)+dx,[q.value for q in v],yerr=[q.se*1.96 for q in v],
                   fmt=marker+'-',c=col,capsize=2.,lw=1.2,ms=4.8,label=lab)
    d.set_xticks(range(3),TICKS)
    d.set(xlim=(-.32,2.32),ylim=(-.53,.55),xlabel='NVSS flux density   [mJy]',
          ylabel='Stack error at 2.1′   [μK]')
    d.set_title('d   Disjoint declination ranges',loc='left',pad=10)
    d.legend(loc='upper left',ncol=2,fontsize=8.3,columnspacing=1.25,handlelength=1.5)
    save(fig,'radio_cost')


def region():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.148,right=.976,bottom=.099,wspace=.50,hspace=.53)
    tests=read('radio_declination_test')
    parts=['common','control','endpoint','total']
    labels=['Shared slope','Control fit','Endpoint fit','Total']
    for ax,term,title in [(a,'main','a   Difference at 2.1′'),(b,'outer','b   Outer contrast')]:
        ax.axvline(0.,lw=.8,c=GREY)
        for i,k in enumerate(parts):
            y=lookup(tests,band='middle',part=k,term=term)
            interval(ax,3-i,y,TEAL if i<3 else RUST)
        ax.axhline(.5,c=GREY,alpha=.5,lw=.7)
        ax.set(ylim=(-.52,3.52))
        style(ax,[3,2,1,0],labels,title,'North − south error   [μK]')
    x=read('radio_declination_main')
    keys=['main','compose','longitude','belt','upper','stable','ten','ra']
    labels=['All','Flux mix','RA overlap','Inner belt','≥10 mJy','Isolated','10′ masks','RA split']
    y=np.arange(len(keys))[::-1]
    c.axvline(0.,lw=.9,c=GREY)
    for term,label,col,mark,dx in [('main','2.1′',BLUE,'D',.115),('outer','Outer',TEAL,'o',-.115)]:
        r=[lookup(x,case=k,band='middle',part='common',model='both',term=term) for k in keys]
        c.errorbar([q.value for q in r],y+dx,xerr=[1.96*q.se for q in r],fmt=mark,c=col,ms=4.,
               label=label,lw=1.15,capsize=1.7)
    c.axhline(.5,c=GREY,alpha=.5,lw=.7)
    c.set(ylim=(-.64,len(keys)-.43))
    style(c,y,labels,'c   Shared slope across selections','Error difference   [μK]')
    t=read('radio_declination_coarse')
    tags=[(12,0),(12,6),(18,0),(18,9),(24,0),(24,12)]
    d.axhline(0.,lw=.9,c=GREY)
    for term,label,col,mark,dx in [('main','2.1′',BLUE,'D',-.10),('outer','Outer',TEAL,'o',.10)]:
        r=[lookup(t,case='main',band='middle',part='total',term=term,width=w,offset=g) for w,g in tags]
        d.errorbar(np.arange(len(tags))+dx,[q.value for q in r],yerr=[1.96*q.se for q in r],
              fmt=mark,c=col,ms=4.,label=label,capsize=2.,lw=1.35)
    d.set_xticks(range(len(tags)),[f'{w}/{g}' for w,g in tags],fontsize=8.8)
    d.set(xlabel='Sky width / offset   [deg]',ylim=(-.73,1.08),ylabel='Total difference   [μK]')
    d.legend(loc='upper center',ncol=2,fontsize=8.6)
    d.set_title('d   Sensitivity to regional deletion',loc='left',pad=10)
    save(fig,'radio_declination')


if __name__=='__main__':
    costs()
    region()
