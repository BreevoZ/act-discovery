"""Z68–69. Fixed positions, paired profiles and out-of-region predictions."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas

BANDS=['low','5_10','10_20','20_50','50_100','100_200','200_500']
TICKS=['<5','5–10','10–20','20–50','50–100','100–200','200–500']
STYLES=[('B','Standard',BLUE,'s'),('T','tSZ deprojected',RUST,'o')]
METHODS=[('B','Standard',GREY,'s'),('scalar','Scalar',BLUE,'D'),
         ('full','Joint',TEAL,'o'),('supervised','Regression',RUST,'^')]


def guide(ax):
    ax.axhline(0.,lw=.85,c=GREY)
    ax.set_xticks(range(len(BANDS)),TICKS,rotation=23,ha='right',fontsize=9.)
    ax.set(xlabel='NVSS flux density   [mJy]',xlim=(-.45,len(BANDS)-.55))


def series(ax,t,terms,markers=True):
    guide(ax)
    for i,(lab,col,mark,u) in enumerate(terms):
        q=[lookup(t,band=h,**u) for h in BANDS]
        x=np.arange(len(BANDS))+.115*(i-.5*(len(terms)-1))
        ax.errorbar(x,[y.value for y in q],yerr=[1.96*y.se for y in q],
            fmt=mark+('-' if markers else ''),color=col,ms=4.4,capsize=2.,lw=1.15,label=lab)


def maps():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.097,right=.975,bottom=.132,wspace=.36,hspace=.55)
    x=read('radio_blackbody_profile')
    for ax,label,title in [(a,'bright','a   Bright components, ≥50 mJy'),
                           (b,'low','b   Faint components, <5 mJy')]:
        ax.axhline(0.,lw=.85,c=GREY)
        ax.axvspan(4.,5.5,fc=GREY,alpha=.09)
        ax.axvline(2.1,lw=.9,ls='--',c=GREY)
        for name,lab,col,m in STYLES:
            q=x[(x.band==label)&(x.cut=='main')&(x['map']==name)&
                x.term.str.fullmatch('r[0-9]{2}')].sort_values('term')
            r=np.arange(.25,5.5,.5)
            ax.fill_between(r,q.value-1.96*q.se,q.value+1.96*q.se,fc=col,alpha=.15)
            ax.plot(r,q.value,marker=m,ms=4.5,lw=1.4,c=col,label=lab)
        ax.set(xlabel='Radius from NVSS position   [arcmin]',xlim=(0.,5.5),
               ylabel='Relative to 4–5.5′   [μK]')
        ax.legend(loc='upper right',fontsize=9.)
        ax.set_title(title,loc='left',pad=10)
    y=read('radio_blackbody_feature')
    v=y[y.cut=='main']
    series(c,v,[(lab,col,m,dict(map=name,term='main')) for name,lab,col,m in STYLES])
    c.set_ylabel('Compensated T   [μK]')
    c.set_title('c   Two maps at 2.1′',loc='left',pad=10)
    terms=[('2.1′',BLUE,'D','main'),('Inner',RUST,'o','inner'),('Outer',TEAL,'s','outer')]
    series(d,v,[(lab,col,m,dict(map='change',term=name)) for lab,col,m,name in terms])
    d.set_ylabel('Map difference   [μK]')
    d.set_title('d   Different changes with radius',loc='left',pad=10)
    for ax in c,d:
        ax.legend(loc='upper left',fontsize=8.7,handlelength=1.6)
    save(fig,'radio_blackbody')


def predictions():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.11,right=.978,wspace=.42,hspace=.57,bottom=.134)
    loss=read('radio_predict_loss')
    t=read('radio_predict_main')
    x=t[t['case']=='main']
    test=read('radio_predict_test')
    pos=np.arange(3)
    for i,(name,lab,col,marker) in enumerate(METHODS):
        q=[lookup(loss,case='main',width=6,model=name,sample='ref',term=h)
           for h in ['main','inner','outer']]
        a.errorbar(pos+.135*(i-1.5),[r.rms for r in q],yerr=[1.96*r.se for r in q],
                   fmt=marker,ms=5.,color=col,label=lab,lw=1.3,capsize=2.)
    a.set_xticks(pos,['2.1′','Inner','Outer'])
    a.set(ylabel='RMS error   [μK]',ylim=(5.45,22.95),xlim=(-.48,2.48))
    a.legend(loc='upper left',fontsize=8.5,ncol=2,columnspacing=1.)
    a.set_title('a   Out-of-region control positions',loc='left',pad=10)
    for band,ax,title in [('bright',b,'b   Stack error, ≥50 mJy'),
                          ('low',c,'c   Stack error, <5 mJy')]:
        ax.axvline(0.,lw=.85,c=GREY)
        for i,h in enumerate(['main','inner','outer']):
            y=lookup(test,band=band,term=h)
            ax.plot([y.low,y.high],[2-i]*2,lw=1.6,c=TEAL,marker='|',ms=9.)
            ax.plot(y.value,2-i,marker='o',ms=5.8,c=TEAL)
            z=lookup(x,band=band,term=h,model='supervised')
            ax.errorbar(z.value,1.81-i,xerr=z.se*1.96,fmt='^',c=RUST,capsize=2.,ms=5.)
        ax.set_yticks(pos,['Outer','Inner','2.1′'])
        ax.tick_params(axis='y',length=0)
        ax.spines['left'].set_visible(False)
        ax.set(ylim=(-.58,2.47),xlabel='Observed − predicted   [μK]')
        ax.set_title(title,loc='left',pad=10)
    series(d,x,[(lab,col,m,dict(model='full',term=name)) for name,lab,col,m in
             [('main','2.1′',BLUE,'D'),('inner','Inner',RUST,'o'),('outer','Outer',TEAL,'s')]])
    d.set_ylabel('Observed − joint   [μK]')
    d.legend(loc='upper left',fontsize=8.7,handlelength=1.6)
    d.set_title('d   Residuals by component flux',loc='left',pad=10)
    save(fig,'radio_predict')


if __name__=='__main__':
    maps()
    predictions()
