"""Z48–49. Independent positions and conditional flux contrasts."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup
from .registration_diagnostics import forest


def external():
    fig,axs=plt.subplots(2,2,figsize=(11.55,7.7))
    fig.subplots_adjust(top=.925,bottom=.096,left=.15,right=.976,hspace=.55,wspace=.61)
    a,b,c,d=axs.ravel()
    t=read('radio_parity')
    s=read('radio_external_test')
    u=read('radio_flow')
    items=[[],[],[],[]]
    for tag,col in [('nvss',TEAL),('sumss',RUST)]:
        name=tag.upper()+'  '
        base=dict(tag=tag,case='all',strata='10deg')
        row=lookup(t,axis='both',**base)
        for key,label in [('assigned','ACT'),('prediction','product'),('counterpart','radio')]:
            items[0].append((name+label,row[key],row[key+'_se'],col))
        raw=lookup(s,tag=tag,method='raster')
        items[0].append((name+'raster',raw.value,raw.se,col))
        for axis,label in [('x','west'),('y','north'),('both','mean')]:
            r=lookup(t,axis=axis,**base)
            items[1].append((name+label,r.counterpart,r.counterpart_se,col))
        for key,label in [('even','even'),('odd','odd'),('loss','sum')]:
            items[2].append((name+label,row[key],row[key+'_se'],col))
        r=lookup(u,tag=tag,case='all',mode='split')
        for key,label in [('w_act','ACT'),('w_radio','radio'),('difference','change')]:
            items[3].append((name+label,r[key],r[key+'_se'],col))
    for ax,group,heading,xlabel,factor in zip((a,b,c,d),items,
          ['a   Class pattern and sky positions','b   Radio positions by axis',
           'c   Product minus observed','d   Change in class B share'],
          ['Cosine   [per thousand]']*3+['Excess over 4/9 or change   [percentage points]'],
          [1000.,1000.,1000.,100./9.]):
        forest(ax,group,heading,xlabel,factor)
        ax.axhline(len(group)*.5-.5,lw=.8,color=GREY,alpha=.3)
    save(fig,'radio_external')


def flux():
    fig,axs=plt.subplots(2,2,figsize=(11.6,7.7))
    fig.subplots_adjust(left=.137,right=.974,top=.925,bottom=.098,hspace=.55,wspace=.58)
    a,b,c,d=axs.ravel()
    t=read('radio_flux_test')
    u=read('radio_flux_local')
    v=read('radio_flux_radius')
    w=read('radio_flux_parts')
    group1,group2=[],[]
    for tag,col in [('nvss',TEAL),('sumss',RUST)]:
        name=tag.upper()+'  '
        for key,label in [('act','ACT'),('radio','radio'),('delta','change')]:
            q=lookup(t,tag=tag,mark=key)
            group1.append((name+label,q['diff'],q.se,col))
        for key,label in [('main','sky'),('distance','radius'),('both','shape + σ'),('all','all')]:
            q=lookup(u,tag=tag,control='offset',strata=key)
            group2.append((name+label,q.value,q.se,col))
    for ax,group,title in [(a,group1,'a   Faint minus bright'),(b,group2,'b   Matching within sky cells')]:
        forest(ax,group,title,'Class B difference   [percentage points]',100./9.)
        ax.axhline(len(group)*.5-.5,lw=.8,color=GREY,alpha=.3)
    c.axhline(0.,lw=1.,color=GREY)
    for key,label,color,fmt,dx in [('faint','< 20 mJy',TEAL,'o',-.06),('bright','≥ 20 mJy',BLUE,'s',.06)]:
        r=v[(v.tag=='nvss')&(v.group==key)]
        c.errorbar(np.arange(len(r))+dx,r.value*100./9.,yerr=r.se*196./9.,
                   fmt=fmt,c=color,ms=5.5,lw=1.55,capsize=2,label=label)
    c.set(xticks=np.arange(5),xticklabels=['0–15','15–25','25–40','40–60','60–90'],
          xlabel='Pair separation   [arcsec]',ylabel='B above 4/9   [percentage points]')
    c.set_title('c   NVSS components by radius',loc='left',pad=10)
    c.legend(fontsize=9.,loc='upper left')
    d.axhline(0.,lw=1.,color=GREY)
    for tag,label,color,fmt,dx in [('nvss','NVSS',TEAL,'o',-.09),('sumss','SUMSS',RUST,'^',.09)]:
        h=w[(w.tag==tag)&(w.split==25.)].set_index('part').loc[['in_in','in_out','out_in','out_out']]
        d.errorbar(np.arange(len(h))+dx,h.contribution*100./9.,yerr=h.contribution_se*196./9.,
                   fmt=fmt,c=color,ms=5.5,lw=1.55,capsize=2,label=label)
    d.set(xticks=np.arange(4),xticklabels=['in / in','in / out','out / in','out / out'],
          xlabel='Faint / bright with split at 25″',ylabel='Contribution   [percentage points]')
    d.set_title('d   Parts of the ACT difference',loc='left',pad=10)
    d.legend(fontsize=9.,loc='lower right',ncol=2)
    save(fig,'radio_flux')


if __name__=='__main__':
    external()
    flux()
