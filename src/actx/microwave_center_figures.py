"""Z51–52. Roots of signed aperture gradients, injections and reference checks."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup
from .registration_diagnostics import forest

TAGS=[('nvss',TEAL,'o'),('sumss',RUST,'s')]


def canvas():
    fig,axes=plt.subplots(2,2,figsize=(11.5,7.65))
    fig.subplots_adjust(left=.119,right=.971,top=.93,bottom=.093,hspace=.51,wspace=.52)
    return fig,axes.ravel()


def paired(ax,labels,points,title,xlabel,lines=(0.,7.5)):
    for z in lines:
        ax.axvline(z,color=GREY,lw=.9,ls='--',alpha=.85)
    x=np.arange(len(labels))[::-1]
    for (tag,color,marker),offset in zip(TAGS,[.15,-.15]):
        a,b=np.array(points[tag]).T
        ax.errorbar(a,x+offset,xerr=b*1.96,fmt=marker,c=color,ms=4.7,
              elinewidth=1.45,capsize=2,label=tag.upper())
    ax.set_yticks(x,labels,fontsize=9.6)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=3)
    ax.set_title(title,loc='left',pad=10)
    ax.set(xlabel=xlabel,ylim=(-.6,x.max()+.6))


def centers():
    fig,(a,b,c,d)=canvas()
    t=read('microwave_shift_curves')
    a.axhline(0.,color=GREY,lw=1.)
    for trial in [3.,7.5]:
        a.axvline(trial,color=GREY,ls='--',lw=.9)
    for tag,col,mark in TAGS:
        r=t[(t.tag==tag)&(t.area=='B_miss')&(t['map']=='tsznull')&
            (t.axis=='both')&(t.radius==2.)&(t.trial>=-1.5)&(t.trial<=12.)]
        a.fill_between(r.trial,r.parallel-1.96*r.parallel_se,
                       r.parallel+1.96*r.parallel_se,fc=col,alpha=.12)
        a.plot(r.trial,r.parallel,marker=mark,color=col,label=tag.upper(),ms=4.6)
    a.set(xlabel='Coordinate displacement   [arcsec]',ylabel='Slope difference   [μK / arcmin]',
          xlim=(-1.7,12.2),xticks=[0.,3.,6.,7.5,9.,12.])
    a.set_title('a   No radio match, 2′ aperture',loc='left',pad=10)
    a.legend(loc='upper right',fontsize=9)
    t=read('microwave_shift_roots')
    vals={}
    for tag,_,_ in TAGS:
        vals[tag]=[]
        for group,name in [('miss','tsznull'),('miss','y4'),('miss','cib4'),
                           ('hit','tsznull'),('hit','y4'),('hit','cib4')]:
            row=lookup(t,tag=tag,area='B_'+group,map=name,axis='both',radius=2.)
            vals[tag].append((row.root,row.deletion))
    paired(b,['Miss   T','y','CIB deproj.','Hit   T','y','CIB deproj.'],vals,
           'b   Moving between samples and maps','Zero of slope   [arcsec]')
    b.axhline(2.5,color=GREY,lw=.6,alpha=.55)
    t=read('microwave_shift_intersection')
    r=lookup(t,tag='joint',grid='fine')
    c.axvspan(r.lo,r.hi,color=BLUE,alpha=.095)
    for k,x in enumerate(['nvss','sumss','joint']):
        row=lookup(t,grid='fine',tag=x)
        col=[TEAL,RUST,BLUE][k]
        c.plot([row.lo,row.hi],[2-k,2-k],c=col,lw=3.,marker='|',ms=12,mew=1.4)
        c.text((row.lo+row.hi)/2.,2.23-k,f'{row.lo:.2f} to {row.hi:.2f}',
               ha='center',va='bottom',color=col,fontsize=9.4)
    c.set_yticks([2,1,0],['NVSS','SUMSS','Common'])
    c.set(xlabel='Allowed displacement   [arcsec]',ylim=(-.53,2.85),xlim=(3.35,8.25))
    c.set_title('c   Joint bands, all temperature scales',loc='left',pad=10)
    t=read('microwave_shift_injection')
    v=t[(t.tag=='nvss')&(t.input_shift==7.5)&(t.axis=='both')&
        (t.radius==2.)&(t.width==1.6)&t.root.notna()].sort_values('extra')
    d.axhline(7.5,color=GREY,ls='--',lw=.9)
    d.axvline(0.,color=GREY,lw=1.)
    d.plot(v.extra,v.root,'o-',color=BLUE,label='Measured',ms=5.3)
    d.set(xlabel='Added centered amplitude / shifted amplitude',ylabel='Zero of slope   [arcsec]',
          xlim=(-.61,1.1),ylim=(1.,16.))
    d.text(.94,8.2,'Input 7.5″',ha='right',color=GREY,fontsize=9.5)
    d.set_title('d   Two Gaussian components',loc='left',pad=10)
    save(fig,'microwave_centers')


def balance():
    fig,(a,b,c,d)=canvas()
    t=read('microwave_uniform_roots')
    z=read('microwave_balance_roots')
    points={}
    for tag,_,_ in TAGS:
        pts=[]
        for k in ['plain','main']:
            row=lookup(t,tag=tag,status='miss',model=k,map='tsznull',axis='both',radius=2.)
            pts.append((row.root,row.deletion))
        for k in ['ordinary','main','center','sides']:
            row=lookup(z,tag=tag,status='miss',case=k,map='tsznull',axis='both',radius=2.,width=6)
            pts.append((row.root,row.root_se))
        points[tag]=pts
    paired(a,['Pooled B','Pooled B − A','Local B','Local B − A','Only (1,1)','Only sides'],
           points,'a   Temperature center by weighting','Zero of slope   [arcsec]',(7.5,))
    a.axhline(3.5,color=GREY,lw=.75,alpha=.6)
    a.set_xlim(1.6,11.15)
    t=read('microwave_exchange_test')
    for tag,_,_ in TAGS:
        points[tag]=[]
        for status in ['miss','hit']:
            r=lookup(t,tag=tag,status=status,test='count')
            points[tag].append((100.*r.mean_center,100.*r.se))
    paired(b,['Miss','Hit'],points,'b   A simple mixture predicts 20%',
           'Central share of A   [%]',(20.,))
    b.legend(loc='lower left',fontsize=9)
    b.set_xlim(9.,22.)
    t=read('microwave_exchange_decomposition')
    for tag,_,_ in TAGS:
        v=lookup(t,tag=tag,test='root',map='tsznull',reference='center')
        points[tag]=[(v[k],v[k+'_se']) for k in ['count','mark','total']]
    paired(c,['Counts','Gradients','Net change'],points,'c   Using only (1,1) instead of all A',
           'Change of zero   [arcsec]',(0.,))
    t=read('microwave_balance_sim')
    items=[]
    keys=[('balanced','main','Balanced'),('coupled','main','Coupled'),
          ('coupled','pooled','Coupled, pooled'),('selection','main','Selection'),
          ('shape','main','Shape'),('mimic','main','Residual only')]
    for k,m,name in keys:
        v=lookup(t,scenario=k,method=m)
        items.append((name,v.bias,v.sd,BLUE if m=='main' else INK))
    forest(d,items,'d   Synthetic skies, 1,024 per case','Mean error   [arcsec]',1.)
    save(fig,'microwave_balance')


if __name__=='__main__':
    centers()
    balance()
