"""Z74–75. Spectral response, faint transfer, and exact disk deletion."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas
from .radio_scatter_figures import intervals,style

STRIPS=[('south','South',RUST,'s',.14),('north','North',TEAL,'o',-.14)]


def curve(ax,data,band,term,scale,title,ylabel):
    ax.axhline(0.,color=GREY,linewidth=.85,zorder=0)
    ax.axvline(-.5,color=GREY,linewidth=.9,ls='--',zorder=0)
    for area,name,col,mk,off in STRIPS:
        r=data[(data.area==area)&(data.band==band)&(data.term==term)&
                  (data.upper==(300 if band=='original' else 30))&(data.lower!=70)]
        if len(r)!=8 or r.n.min()<10:
            raise ValueError('spectral bins')
        ax.errorbar(r.median_alpha,r.value*scale,yerr=r.se*scale,fmt=mk+'-',c=col,
                    capsize=2.,ms=4.6,lw=1.2,label=name)
    ax.set_title(title,loc='left',pad=10)
    ax.set(xlabel='Radio index α   (843 to 1400 MHz)',ylabel=ylabel,xlim=(-1.43,.45))
    ax.legend(loc='lower left',fontsize=8.8,ncol=1,handlelength=1.8)


def contrast(ax,tab,test,term,cases,labels,title,unit,factor):
    ax.axvline(0.,color=GREY,lw=.9)
    ax.axhline(len(labels)-1.5,color=GREY,lw=.6,alpha=.4)
    for area,name,col,mk,off in STRIPS:
        for j,case in enumerate(cases):
            pos=len(cases)-1-j+off
            if case=='main':
                v=lookup(test,area=area,term=term)
                intervals(ax,v,col,pos,factor,mk)
            else:
                v=lookup(tab,area=area,case=case,term=term)
                ax.errorbar(v.value*factor,pos,xerr=1.96*v.se*factor,fmt=mk,c=col,
                        ms=4.2,capsize=1.8,markerfacecolor='white',lw=1.2)
    style(ax,labels,title,unit)


def profiles(faint):
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.133,right=.973,hspace=.58,wspace=.5)
    base='radio_fainter' if faint else 'radio_spectrum'
    band='faint' if faint else 'original'
    data=read('radio_fainter_bins')
    main=read(base+'_main')
    test=read(base+'_test')
    if faint:
        main=main[main.band==band]
        test=test[test.band==band]
        label='18–30 mJy'
        effect='per Δα = 0.5'
        cases=['main','match5','compact','no_cluster','steep','tight10']
        labels=['Main','Within 5″','Compact','No cluster','Steep only','10′ cut']
    else:
        label='30–300 mJy'
        effect='flat − steep'
        cases=['main','compact','shape','two_errors','flux_under70','flux70']
        labels=['Main','Compact','Adjusted','2σ margin','30–70 mJy','70–300 mJy']
    curve(a,data,band,'S_gap',100.,'a   Clearance at '+label,'Source − 24′ control   [pp]')
    curve(b,data,band,'pair_Y_1',1.,'b   Retained components','Paired y   [10⁻⁶]')
    contrast(c,main,test,'S_gap',cases,labels,'c   Mask, '+effect,'Adjusted clearance   [pp]',100.)
    contrast(d,main,test,'pair_Y_1',cases,labels,'d   Microwave, '+effect,'Adjusted paired y   [10⁻⁶]',1.)
    save(fig,base)


def plot_rows(ax,rows,names,title,xlabel,interval=1.96):
    ax.axvline(0.,color=GREY,lw=.8)
    for area,name,col,mk,off in STRIPS:
        a,b=np.array(rows[area]).T
        ypos=np.arange(len(a))[::-1]+off
        ax.errorbar(100.*a,ypos,xerr=interval*100.*b,color=col,fmt=mk,
                  capsize=2.,lw=1.25,ms=4.65,label=name)
    style(ax,names,title,xlabel)


def overlap():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.132,right=.973,wspace=.50,hspace=.57)
    tab=read('radio_fainter_overlap')
    for i,(band,unit) in enumerate([('original','Flat − steep   [pp]'),('faint','Per Δα = 0.5   [pp]')]):
        t=tab[tab.band==band]
        for j in [0,1]:
            ax=([a,b] if j==0 else [c,d])[i]
            if j==0:
                labels=['Total','Centered','Shared','Unique','Other']
                keys=[('main',k) for k in ['fail','found','overlap','unique','background']]
                title=['a   Rejection at 30–300 mJy','b   Rejection at 18–30 mJy'][i]
            else:
                labels=['40″','60″','90″','120″','Native 40″','Island']
                keys=[(k,'background') for k in ['main','larger','ninety','wide','native','island']]
                title=['c   Remaining at 30–300 mJy','d   Remaining at 18–30 mJy'][i]
            rows={}
            for area,*_ in STRIPS:
                rows[area]=[]
                for case,term in keys:
                    v=lookup(t,area=area,case=case,term=term)
                    rows[area].append((v.value,v.se))
            plot_rows(ax,rows,labels,title,unit)
    a.legend(loc='lower right',ncol=1,fontsize=8.7)
    save(fig,'radio_mask_overlap')


if __name__=='__main__':
    profiles(False)
    profiles(True)
    overlap()
