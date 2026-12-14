"""Z47. Matched radio-component rates and independent positions."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup
from .registration_diagnostics import forest
from .lattice_figures import heat


def comparison():
    fig=plt.figure(figsize=(11.25,7.8))
    gs=fig.add_gridspec(2,3,left=.072,right=.977,bottom=.09,top=.914,
                       hspace=.52,wspace=.47,width_ratios=(1.,1.,1.05))
    t=read('radio_aligned')
    q=read('radio_test')
    v=read('radio_sensitivity')
    for j,key in enumerate(['nvss','sumss']):
        z=t[(t['sample']==key)&(t.mark=='main')]
        title=key.upper()
        heat(fig.add_subplot(gs[j,0]),z,'n','ad'[j]+'   '+title+' fields',300.,4050.)
        heat(fig.add_subplot(gs[j,1]),z,'rate','be'[j]+'   Excess per field',.2,.85,'.3f')
        a=fig.add_subplot(gs[j,2])
        cases=[('AvB','main','A minus B',TEAL),('periodic','main','Periodic',RUST),
          ('periodic','offset7','7′ controls',RUST),('periodic','offset18','18′ controls',RUST),
          ('periodic','compact','Compact',BLUE),('periodic','bright','≥ 20 mJy',BLUE),
          ('periodic','faint','< 20 mJy',BLUE)]
        a.axvline(0.,lw=1.,color=GREY)
        a.axhline(5.5,color=GREY,alpha=.3,lw=.7)
        for i,(test,case,label,c) in enumerate(cases):
            row=lookup(q if case=='main' else v,tag=key,test=test,case=case)
            if case=='main':
                lo,hi=row.lo95,row.hi95
            else:
                lo,hi=row.value-1.96*row.se,row.value+1.96*row.se
            a.plot([lo,hi],[6-i,6-i],lw=1.8,c=c)
            a.plot([row.value],[6-i],'o',ms=5,c=c)
        a.set_yticks(np.arange(7)[::-1],[z[2] for z in cases],fontsize=9.2)
        a.tick_params(axis='y',length=0,pad=0)
        a.spines['left'].set_visible(False)
        a.set(xticks=[0.,.1,.2,.3],xlim=(-.018,.36),ylim=(-.5,6.55),xlabel='Excess contrast')
        a.set_title('cf'[j]+'   Tests and checks',loc='left',pad=10,fontsize=10.8)
    save(fig,'radio_classes')


def sky():
    fig,axes=plt.subplots(2,2,figsize=(11.,7.65))
    fig.subplots_adjust(top=.927,bottom=.092,left=.107,right=.98,hspace=.55,wspace=.47)
    a,b,c,d=axes.ravel()
    t=read('radio_position')
    z=read('astrometry_mode')
    v=z[z.group.str.startswith('lat')]
    a.axhline(15.,color=GREY,lw=.9,ls='--')
    a.errorbar(v.group.str.slice(3).astype(int)+5,v.dec_north,yerr=1.96*v.se_n,
           fmt='o-',color=GREY,lw=.95,ms=4,capsize=1.7,label='X-ray')
    for k,tag,dx,col,mark in [('nvss','NVSS',1.4,TEAL,'s'),('sumss','SUMSS',-1.4,RUST,'^')]:
        v=t[(t.tag==k)&t.group.str.startswith('band')]
        a.errorbar(v.group.str.slice(4).astype(int)+5+dx,v.dec_north,yerr=1.96*v.se_n,
              fmt=mark,c=col,lw=1.4,ms=5,capsize=2,label=tag)
    a.set_title('a   Northward displacement',loc='left',pad=10)
    a.set(xlabel='Declination   [deg]',ylabel='Peak   [arcsec]',ylim=(7.4,20.))
    a.legend(ncol=3,loc='lower center',fontsize=8.9,columnspacing=1.)
    w=read('radio_transfer_test')
    rows=[]
    for k,txt in [('main','S'),('I','I')]:
        for key,col in [('nvss',TEAL),('sumss',RUST)]:
            h=lookup(w,sample=key+'_'+k,ref='uniform')
            rows.append((key.upper()+'  '+txt,h.gain,h.se,col))
    forest(b,rows,'b   X-ray corrections on radio data','Gain per thousand')
    w=read('radio_phase')
    rows=[]
    for key,col in [('nvss',TEAL),('sumss',RUST)]:
        for test,txt in [('both','cos'),('sine','sin')]:
            h=lookup(w,sample=key,test='main',statistic=test)
            rows.append((key.upper()+'  '+txt,h.value,h.se,col))
    forest(c,rows,'c   Adjacent pairs','Absolute phase contrast',1.)
    w=read('radio_migration')
    rows=[]
    for key,col in [('nvss',TEAL),('sumss',RUST)]:
        for test,txt in [('both','axis'),('cross_both','cross')]:
            h=lookup(w,tag=key,case='main',statistic=test)
            rows.append((key.upper()+'  '+txt,h.value,h.se,col))
    forest(d,rows,'d   Aligned positional difference','Class 0 minus class 2   [arcsec]',1.)
    save(fig,'radio_positions')


if __name__=='__main__':
    comparison()
    sky()
