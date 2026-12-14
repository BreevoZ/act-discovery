"""Z36. Compare observed half catalogs to the corresponding complete-catalog prediction."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,TEAL,RUST,INK,GREY,lookup,legend
from .rank_figures import cross

MODELS=[('base','60′ fit',BLUE,'o'),('short','3.7′ fit',RUST,'s')]
YFIELDS=[('y4','Ordinary y'),('cib4','CIB constraint')]
LABELS=[('gram','Training only'),('kernel','Projection only'),('plain','Neither'),('both','Both')]


def axis(ax,y,txt,xlabel,title):
    cross(ax)
    ax.set_yticks(y,txt)
    ax.tick_params(axis='y',length=0,pad=4)
    ax.spines['left'].set_visible(False)
    ax.set_ylim(min(y)-.6,max(y)+.6)
    ax.set_xlabel(xlabel,labelpad=6)
    ax.set_title(title,loc='left',pad=12)


def spread():
    tab=read('inverse_masks')
    vals=read('inverse_bias')
    fig,(a,b)=plt.subplots(1,2,figsize=(11.7,4.82))
    fig.subplots_adjust(top=.805,bottom=.176,left=.138,right=.975,wspace=.33)
    legend(fig,[r[1:] for r in MODELS],.997)
    for ax,keys,tag in [(a,LABELS,'a   All four treatments'),(b,LABELS[2:],'b   Zoom on the smaller errors')]:
        y=np.arange(len(keys))[::-1].astype(float)
        for (choice,txt),x in zip(keys,y):
            for i,(model,label,c,m) in enumerate(MODELS):
                v=tab[(tab.adjust==choice)&(tab.field=='y4')&(tab.model==model)]
                r=lookup(vals,field='y4',adjust=choice,model=model)
                err=v.error.values*1.e3
                if len(err)!=32 or not np.isclose(err.mean(),r.value*1.e3):
                    raise ArithmeticError('realization count')
                h=x+(1.-2*i)*.153
                ax.scatter(err,np.full_like(err,h),s=13,marker=m,alpha=.29,color=c,edgecolors='none')
                dx=1.e3*(r.upper-r.value)
                ax.errorbar(r.value*1.e3,h,xerr=dx,fmt=m,color=c,mec='white',mew=.8,
                         ms=6.8,capsize=2.6,elinewidth=2.,zorder=4)
        axis(ax,y,[r[1] for r in keys],r'Prediction error   [$10^{-9}$ in y]',tag)
        ax.axhspan(-.44,.44,color=TEAL,alpha=.064,lw=0,zorder=-8)
        ax.margins(x=.055)
    save(fig,'inverse_spread')


def coverage():
    direct=read('inverse_tests')
    control=read('inverse_control')
    ratio=read('inverse_precision')
    fig,(a,b)=plt.subplots(1,2,figsize=(11.8,5.06),gridspec_kw={'width_ratios':[1.1,1.]})
    fig.subplots_adjust(top=.813,bottom=.18,left=.179,right=.98,wspace=.16)
    legend(fig,[('Direct mask check',BLUE,'o'),('Subtract linear variation',TEAL,'s')],1.)
    y=[3.8,2.8,1.0,0.]
    names=[]
    a.axvspan(-1.,1.,color=TEAL,alpha=.085,lw=0,zorder=-6)
    for edge in [-1,1]:
        a.axvline(edge,color=TEAL,alpha=.7,lw=.85,ls='--',zorder=-4)
    for i,x in enumerate(y):
        field,title=YFIELDS[i%2]
        model,txt,c,m=MODELS[i//2]
        names.append(txt+'  ·  '+title)
        for j,(data,color,mark) in enumerate([(direct,BLUE,'o'),(control,TEAL,'s')]):
            r=lookup(data,model=model,field=field)
            factor=100./abs(r.truth)
            ds=(r.family_hi-r.value)*factor
            a.errorbar(r.value*factor,x+.12-.24*j,xerr=ds,fmt=mark,color=color,capsize=2.8,
                ms=5.4,elinewidth=1.6,zorder=4)
        row=lookup(ratio,model=model,field=field,adjust='both')
        dx=[[row.ratio-row.lower],[row.upper-row.ratio]]
        b.errorbar(row.ratio,x,xerr=dx,fmt='D',ms=5.1,capsize=2.8,elinewidth=1.7,color=INK,zorder=3)
    axis(a,y,names,'Bias relative to original prediction   [%]','a   Is bias within one per cent?')
    axis(b,y,[],'RMSE with both corrections / RMSE with neither','b   Accuracy of one half sample')
    b.axvline(1.,color=GREY,lw=1.1,ls='--',zorder=-4)
    b.set_xlim(max(.0,min(ratio[ratio.adjust.eq('both')&ratio.field.isin(['y4','cib4'])].lower.min(),1.)-.14),
            max(ratio[ratio.adjust.eq('both')&ratio.field.isin(['y4','cib4'])].upper.max(),1.)+.13)
    b.text(.02,.98,'Lower is better',transform=b.transAxes,va='top',fontsize=9,color=GREY)
    for ax in [a,b]:
        ax.axhline(1.9,lw=.85,alpha=.36,color=GREY)
    save(fig,'inverse_precision')


if __name__=='__main__':
    spread()
    coverage()
